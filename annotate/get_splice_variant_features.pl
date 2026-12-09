#! /usr/bin/env perl
use strict;
use Time::HiRes 'gettimeofday';
use GenomeTypeObject;
use File::Temp;
use JSON::XS;
use File::Slurp;
use IPC::Run qw(run);
use Cwd;
use gjoseqlib;
use Getopt::Long::Descriptive;
use List::Util qw(max min);

#  ---------------------------------------------------------------------------
#  MULTI-INTRON SINCE 1 DEC 2026 (commit fe6031c4). A reference may carry
#  several SD/SA pairs, one per intron; those go through multi_splice() below.
#  One-pair references take the original path unchanged.
#
#  If you are merging an older working copy of this file onto main, resolve
#  conflicts hunk by hunk. Never take "theirs" for the whole file: that
#  silently drops multi_splice() and every 3+ exon product (polyomavirus 17kT,
#  T', sT exon sets; adenovirus UXP_SPLICED) stops being called, with no error.
#  Check with:  annotate/tests/splice_multi_intron/run.sh   (PASS x2, ~10 s)
#  ---------------------------------------------------------------------------

# Try to load version module; fall back to "dev" if not available
my $tool_version;
eval {
    require LowVanVersion;
    $tool_version = LowVanVersion::get_version();
};
if ($@ || !$tool_version) {
    $tool_version = "dev";
}



my $program_description = <<'END_DESCRIPTION';
This program performs feature calling for spliced viral proteins.  It reads and writes GTO files.
It works by using a set of hand-curated nucleotide sequences.  The program first finds 
a BLASTn match to one of the reference sequqences, and then evaluates the match at the spice donor (SD)
and splice acceptor (SA) sites.  There must be conservation in the splice donor and splice acceptor sites
for it to work.

The reference sequences are formatted in their fasta headers as follows:

>valid sequence ID from a repo
*space* 
SD:SD_Region_Start-SD_Region_End;Last_nt_of_SD 
*space*
SA:SA_Region_Start-SA_Region_End;First_nt_of_SA 





END_DESCRIPTION

my $default_data_dir = $ENV{LOWVAN_DATA_DIR} // "/home/jjdavis/bin/Viral_Annotation";

my ($help, $tmp); 
my($opt, $usage) = describe_options(
    "\n$program_description\nUsage: %c %o",  
				    ["input|i=s"            => "Input GTO"],
				    ["output|o=s"           => "Output GTO"],
				    ["cov|c=i"              => "Overall Minimum BLASTn percent query coverage (D = 95)", { default => 95 }],
				    ["id|p=i"               => "Overall Minimum BLASTn percent identity  (D = 95)", { default => 95 }],
				    ["threads|a=i"          => "Threads for the BLASTN (D = 24))", { default => 24 }],
				    ["json|j=s"             => "Full path to the JSON opts file", {default => "$default_data_dir/Viral_PSSM.json"}],
				    ["dir|d=s"              => "Full path to the directory hand curated transcripts", {default => "$default_data_dir/Splice-Variants"}],
				    ["tmp|t=s"              => "Declare name for temp dir (D = randomly named in cwd)"], 
				    ["help|h"               => "Show this help message", { shortcircuit => 1 } ],
				    ["version|v"            => "Show version information", { shortcircuit => 1 } ],
				    ["debug|b"              => "Enable debugging"],
				    ["seqs|s"             => "Dump sequences to STDERR"]
);

if ($opt->version) {
    print "get_splice_variant_features.pl version $tool_version\n";
    exit 0;
}
print $usage->text and exit if $opt->help;
die($usage->text) if @ARGV != 0;

if ($opt->tmp){$tmp = $opt->tmp;}
else {$tmp = File::Temp->newdir(CLEANUP => ($opt->debug ? 0 : 1))}
print STDERR "Tempdir=$tmp\n" if $opt->debug;

my $dir = $opt->dir;

my $genome_in = GenomeTypeObject->create_from_file($opt->input);
$genome_in or die "Error reading and parsing input";
#  See the matching note in get_transcript_edited_features.pl. A GTO with no
#  features is a genome that routed and matched no profile, not an error:
#  there is nothing to splice, so pass it through untouched. Dying here takes
#  annotate_viral_genome.pl down with exit 255 and leaves a ZERO-BYTE output,
#  which makes a correctly-routed genome look unrouted.
unless ($genome_in->{features}->[0])
{
	print STDERR "No features in GTO; nothing to splice, passing it through\n";
	$genome_in->destroy_to_file($opt->output);
	exit 0;
}

my $base = getcwd;


# Get the viral family from the GTO
my $fam = $genome_in->{viral_family};
$fam or die "GTO has no viral_family field (not annotated by LowVan?)\n";


# Next we read the JSON opts file to see if there are any spliced features that we need to find
my $json  = decode_json(read_file($opt->json));
$genome_in or die "Error reading json protein feature data";

my @to_analyze;
foreach (keys %{$json->{$fam}->{features}})
{
	my $prot = $_;
	if ($json->{$fam}->{features}->{$prot}->{special} eq "splice")
	{
		my $anno = $json->{$fam}->{features}->{$prot}->{anno};
		my $symbol = $json->{$fam}->{features}->{$prot}->{gene_symbol};
		my $feature_type = $json->{$fam}->{features}->{$prot}->{feature_type};

		#  Per-module splice thresholds.  The global defaults (95/95) suit a short
		#  reference like influenza M2 (~1 kb).  A taxon whose intron forces a long
		#  reference needs its own value:  HIV-1 TAT/REV span D4->A7 (~3 kb, the
		#  intron carries the RRE) and at 95% identity only 41.8% of genomes have
		#  any reference partner -- adding references does not help, because the
		#  gap is real inter-subtype divergence (10-15%).  At 85% it is 98.0%.
		#  Feature-level wins over module-level, which wins over the CLI value,
		#  so an unset module behaves exactly as before.
		my $f_id  = $json->{$fam}->{features}->{$prot}->{splice_id}
		         // $json->{$fam}->{splice_id}  // $opt->id;
		my $f_cov = $json->{$fam}->{features}->{$prot}->{splice_cov}
		         // $json->{$fam}->{splice_cov} // $opt->cov;

		#  wrap: the product crosses the ENDS of the deposited sequence (EBV
		#  LMP-2A: exon 1 sits right of the fused terminal repeats, exons 2-8 at
		#  the left end). A linear contig never holds that span unbroken, so the
		#  feature is searched against a WRAPPED view of each contig -- its last
		#  K nt joined to its first K -- and the call is mapped back to the
		#  contig's own coordinates (unwrap_loc). Only flagged features see the
		#  wrapped view, so nothing else can be called twice near the ends.
		#  This flag is about the ENDS OF THE CONTIG and nothing else.
		my $f_wrap = $json->{$fam}->{features}->{$prot}->{wrap} ? 1 : 0;

		#  chain_hsps: join several collinear alignment blocks of ONE reference
		#  into one alignment. Needed whenever something inside the reference
		#  breaks the alignment -- a strain-variable intron, an N run, an indel
		#  -- which has nothing to do with the ends of the contig. Measured on
		#  the Orthoherpesviridae build (9 Dec 2026): without it, HSV-1 RL2
		#  (ICP0) was called in 2 of 40 genomes, HCMV UL37 (vMIA) in 0 of 40 and
		#  KSHV K8.1 in 2 of 40, every miss being a reference whose alignment
		#  broke INSIDE an intron. Default ON; set chain_hsps: 0 to switch it
		#  off for one feature. A wrapped feature is always chained, because its
		#  repeat intron varies in N runs and in copy number between deposits.
		my $f_chain = exists $json->{$fam}->{features}->{$prot}->{chain_hsps}
		            ? ($json->{$fam}->{features}->{$prot}->{chain_hsps} ? 1 : 0) : 1;

		push @to_analyze, ([$prot, $anno, $feature_type, $symbol, $f_id, $f_cov, $f_wrap, $f_chain]);
	}
}

# If there are spliced features then we set up the blast
print STDERR "\n\nSearching for spliced features\n------------------------------------\n"; 
print STDERR "\n$fam detected from GTO\n\n"; 

if (scalar @to_analyze)
{
	my %features;

	mkdir ($tmp); 
	chdir ($tmp);
	
	my $contigs = $genome_in->{id}."."."contigs"; 
	$genome_in->write_contigs_to_file($contigs);
	
	#make the blastn db in the temp dir.
	my $make_db = run("makeblastdb -dbtype nucl -in $contigs >/dev/null");

	if (!$make_db)
	{
		print STDERR "get_splice_variant_features:  makeblastdb failed with rc=$?. Stdout:\n";
	}

	#  The wrapped view, built only when some feature asks for it. Each contig
	#  of length L becomes <id>__WRAP__<L>__<K>: its last K nt then its first K,
	#  K = min(WRAP_K, int(L/2)) so the halves never overlap.
	my $WRAP_K = 30000;
	my $wrapdb = "$contigs.wrap";
	if (grep { $_->[6] } @to_analyze)
	{
		open(my $W, ">", $wrapdb) or die "Cannot write $wrapdb: $!";
		for my $c (@{$genome_in->{contigs}})
		{
			my $s = $c->{dna}; my $L = length($s);
			next if $L < 2;
			my $K = $L < 2 * $WRAP_K ? int($L / 2) : $WRAP_K;
			print $W ">$c->{id}__WRAP__${L}__$K\n", substr($s, $L - $K), substr($s, 0, $K), "\n";
		}
		close $W;
		run("makeblastdb -dbtype nucl -in $wrapdb >/dev/null")
			or print STDERR "get_splice_variant_features: makeblastdb of the wrapped view failed\n";
	}

	# create the GTO analysis event.
	my $event = {
 	   tool_name => "LowVan Splice Variant Features",
 	   tool_version => $tool_version,
  	   execution_time => scalar gettimeofday,
	};
	my $event_id = $genome_in->add_analysis_event($event);


	#cycle through the splice variant features and search for them one at a time with blastn.
	for my $i (0..$#to_analyze)
	{
		my $name   = $to_analyze[$i][0];
		my $anno   = $to_analyze[$i][1];
		my $ft     = $to_analyze[$i][2];
		my $symbol = $to_analyze[$i][3];
		my $f_id   = $to_analyze[$i][4];
		my $f_cov  = $to_analyze[$i][5];
		my $f_wrap = $to_analyze[$i][6];
		my $f_chain = $to_analyze[$i][7];

		print STDERR "Analyzing $name  (min id = $f_id, min cov = $f_cov)\n";
		my $query = "$dir/$fam/$name.fasta";

		#  A feature declared in the JSON with no reference file behind it used to
		#  abort the ENTIRE genome: the cp failed, blastn wrote nothing, and
		#  decode_json died on the empty file, so every remaining splice feature
		#  was lost too.  Skip the feature and carry on instead -- one undeclared
		#  reference set must not cost a genome its other splice calls.
		unless (-s $query)
		{
			warn "No reference file for $fam/$name ($query) -- skipping this feature.\n";
			next;
		}

		run ("cp $query .");

		my $make_db2 = run("makeblastdb -dbtype nucl -in $name.fasta >/dev/null");

			if (!$make_db2)
			{
				print STDERR "get_splice_variant_features:  makeblastdb failed with rc=$?. Stdout:\n";
			}

			my @blast_parms = (
		      "-query",         $query,
		      "-db",            ($f_wrap ? $wrapdb : $contigs), #### fix this in the original program
		      "-evalue",        0.5,
		      "-reward",          2,
		      "-penalty",        -3,
		      "-word_size",      28,
		      "-outfmt",          15,
		      "-soft_masking",   "false",
		      "-dust",           "no",
		      "-perc_identity",  $f_id,
		      (($f_wrap || $f_chain) ? () : ("-qcov_hsp_perc", $f_cov)),
		      "-num_threads",    $opt->threads);

		#  A wrapped feature's first intron spans the fused terminal repeats.
		#  Deposits leave them as runs of N and carry different numbers of
		#  repeat copies, so no single HSP spans a reference: EBV 10376.11324
		#  against its OWN reference gave three HSPs (3775 + 761 + 2085 of 6729
		#  nt), and the 125 shortest-distinct references gave none at 95/95.
		#  X-drop 5000 bridged the N runs but cost ~3 s per reference per
		#  genome (24 min for one genome at 1167 references) and still could
		#  not bridge a copy-number difference. Wrapped features are instead
		#  searched without a per-HSP coverage filter and their HSPs CHAINED
		#  (chain_blastn_hsps): a call needs every splice-site window and every
		#  internal exon base inside a real HSP, so the chain's gaps can only
		#  fall in introns. Every other feature searches exactly as before.


		my $do_blast = run(["blastn", @blast_parms], ">", "$name.json", "2>", "$name.blastn.stderr.txt");
		unless (-s "$name.json")
		{
			warn "BLASTn produced no output for $fam/$name -- skipping this feature.\n";
			next;
		}
		open (IN, "<$name.json") or do { warn "Cannot open JSON BLASTn output file $name.json\n"; next; };
		my $raw = scalar read_file(\*IN);
		close IN;
		my $results = eval { decode_json($raw) };
		if ($@ || !$results)
		{
			warn "Unparseable BLASTn JSON for $fam/$name -- skipping this feature.\n";
			next;
		}
		
		
		#Gather in the best match.
		#  Chaining is ADDITIVE: the single-HSP path runs first, over results
		#  filtered exactly as -qcov_hsp_perc would have filtered them, so every
		#  call made today is still made. A chain is used only for a subject
		#  that path found nothing on, and only when it joins TWO OR MORE
		#  blocks -- so this recovers broken alignments and changes nothing
		#  else. A wrapped feature goes straight to the chainer, the only path
		#  that understands wrapped coordinates.
		my $matches;
		if ($f_wrap)
		{
			$matches = chain_blastn_hsps($results, $f_id, $f_cov, 1);
		}
		else
		{
			$matches = best_blastn_match_by_loc($f_chain ? filter_by_qcov($results, $f_cov) : $results);
			if ($f_chain)
			{
				my $ch = chain_blastn_hsps($results, $f_id, $f_cov, 2);
				for my $sid (keys %$ch)
				{
					next if exists $matches->{$sid};
					my ($k) = keys %{$ch->{$sid}};
					$matches->{$sid} = $ch->{$sid};
					print STDERR "Chained $ch->{$sid}{$k}{NHSP} alignment blocks for $name on $sid\n";
				}
			}
		}
		

		#Create a hash of valid Sequence Donor and Sequence Acceptor sites. 
		open (IN, "<$name.fasta") or die "cannot open query sequence file to find valid SDs and SAs.\n";
		my @refs = &gjoseqlib::read_fasta(\*IN);
		my (%SDs, %SAs, @mSD, @mSA);
		for my $i (0..$#refs)
		{
			my ($sd_s, $sd_e, $sd_l, $sa_s, $sa_e, $sa_f) = $refs[$i][1] =~ /SD:(\d+)-(\d+);(\d+) SA:(\d+)-(\d+);(\d+)/;			
			my $SD = uc(substr($refs[$i][2], ($sd_s - 1), ($sd_e - $sd_s)+1));
			my $SA = uc(substr($refs[$i][2], ($sa_s - 1), ($sa_e - $sa_s)+1));
			$SDs{$SD} = 1;
			$SAs{$SA} = 1;

			#  Second and later junctions of a MULTI-INTRON reference (see
			#  multi_splice below). Windows are pooled per junction INDEX, so
			#  junction 2 of one reference is only ever compared with
			#  junction 2 of another. A one-intron reference adds nothing here.
			my @pp = $refs[$i][1] =~ /SD:(\d+)-(\d+);(\d+) SA:(\d+)-(\d+);(\d+)/g;
			for (my $j = 6; $j + 5 <= $#pp; $j += 6)
			{
				my $k = $j / 6;
				$mSD[$k]{uc(substr($refs[$i][2], $pp[$j] - 1, $pp[$j+1] - $pp[$j] + 1))} = 1;
				$mSA[$k]{uc(substr($refs[$i][2], $pp[$j+3] - 1, $pp[$j+4] - $pp[$j+3] + 1))} = 1;
			}
		}
		
		foreach (keys %$matches)
		{
			my $sid = $_;
			foreach (keys %{$matches->{$sid}})
			{
				my $from    = $_; 
				my $to      = $matches->{$sid}->{$from}->{TO};
				my $sseq    = $matches->{$sid}->{$from}->{HSEQ};
				my $qseq    = $matches->{$sid}->{$from}->{QSEQ};
				my $iden    = $matches->{$sid}->{$from}->{IDEN};
				my $ali_len = $matches->{$sid}->{$from}->{ALI_LEN};				
				my $qfrom   = $matches->{$sid}->{$from}->{QFROM};				
				my $qto     = $matches->{$sid}->{$from}->{QTO};				
				
				# Determine strand orientation
        		my $is_reverse = ($from > $to);
				my $strand = $is_reverse ? "-" : "+";

				my $pid     =  $matches->{$sid}->{$from}->{PID}  // (($iden/$ali_len) * 100);
				my $qcov    =  $matches->{$sid}->{$from}->{QCOV} // (($ali_len/(length $qseq)) * 100);
				my $qtitle  =  $matches->{$sid}->{$from}->{QTITLE};
				
				print STDERR "Best Match: $qtitle\n";
				print STDERR "Percent Identity = $pid\n";
				print STDERR "Query (reference) Coverage = $qcov\n";

				#If all inclusion critreria are met:
				
				
				if ( ($pid >= $f_id) && ($qcov >= $f_cov) )
				{
					#  A reference carrying MORE THAN ONE SD/SA pair describes a
					#  CDS with several introns (polyomavirus 17kT, T'135, truncT,
					#  57kT, Epsilonpolyomavirus LT; avian polyomavirus VP4). Those
					#  go to multi_splice(). A one-pair reference never enters it,
					#  so every existing reference set is called exactly as before.
					my @pairs = $qtitle =~ /SD:(\d+)-(\d+);(\d+) SA:(\d+)-(\d+);(\d+)/g;
					if (@pairs > 6)
					{
						my $m = multi_splice(\@pairs, $qseq, $sseq, $qfrom, $from, $to, $ali_len,
						                     $sid, $is_reverse, $strand, \%SDs, \%SAs, \@mSD, \@mSA, $name, $opt->seqs);
						if ($m)
						{
							push(@{$features{$ft}}, {
								type        => $ft,
								contig      => $sid,
								aa_sequence => $m->{aa},
								location    => $m->{loc},
								product     => $anno,
								symbol      => $symbol,
								pssm        => ([["LOWVAN", "$fam.$name", $anno, "LowVan Splice Variant Feature $tool_version"]]),
							});
						}
						next;
					}

				
					# Parse splice site coordinates from query title
					my ($sd_start, $sd_end, $sd_last, $sa_start, $sa_end, $sa_first) = $qtitle =~ /SD:(\d+)-(\d+);(\d+) SA:(\d+)-(\d+);(\d+)/;
					unless (defined $sd_start && defined $sd_end && defined $sd_last
					     && defined $sa_start && defined $sa_end && defined $sa_first)
					{
						warn "$name incorrectly formatted fasta header in query\n$qtitle\n";
						next;   # cannot compute relative coords without a valid header
					}


					# Compute "relative" dna coordinates from the blastn alignment
					# These will always be in the (+) direction because the references must be in the plus.
					#
					# These offsets index the GAPPED alignment strings, so they cannot be
					# plain arithmetic on query coordinates: every gap in the query before a
					# splice site shifts the extracted motif by one column and the exact-match
					# lookup below then fails.  Walk the query to map each query position to
					# its alignment column instead.  With a gapless alignment this reduces to
					# the old ($pos - $qfrom), so gapless callers are unaffected.
					my @qcol;
					{
						my $qp = $qfrom - 1;
						my @qc = split //, $qseq;
						for my $c (0 .. $#qc)
						{
							if ($qc[$c] ne '-') { $qp++; $qcol[$qp] = $c; }
						}
					}
					my $qlo = $qfrom;
					my $qhi = $#qcol;
					my $map = sub {
						my $p = shift;
						return undef if $p < $qlo || $p > $qhi;
						return $qcol[$p];
					};

					my $rel_sd_start = $map->($sd_start);
					my $rel_sd_end   = $map->($sd_end);
					my $rel_sa_start = $map->($sa_start);
					my $rel_sa_end   = $map->($sa_end);
					my $rel_sd_last  = $map->($sd_last);
					my $rel_sa_first = $map->($sa_first);

					unless (defined $rel_sd_start && defined $rel_sd_end
					     && defined $rel_sa_start && defined $rel_sa_end
					     && defined $rel_sd_last  && defined $rel_sa_first)
					{
						print STDERR "Splice site falls outside the aligned region for $name, skipping.\n";
						next;
					}

					# Ensure coordinates are within bounds and positive
					$rel_sd_start = max(0, $rel_sd_start);
					$rel_sd_end   = min($ali_len - 1, max(0, $rel_sd_end));
					$rel_sa_start = max(0, $rel_sa_start);
					$rel_sa_end   = min($ali_len - 1, max(0, $rel_sa_end));
					
					# Extract splice site aa sequences for validation
					#my $ref_SD = substr($qseq, $rel_sd_start, ($rel_sd_end - $rel_sd_start) + 1);
					#my $ref_SA = substr($qseq, $rel_sa_start, ($rel_sa_end - $rel_sa_start) + 1);
					
					#  Strip alignment gaps so the lookup sees the subject's own bases across
					#  the window.  A real indel at the splice site leaves a motif of the
					#  wrong length, which correctly fails the lookup.  Gapless alignments
					#  are unchanged by this.
					my $sub_SD = substr($sseq, $rel_sd_start, ($rel_sd_end - $rel_sd_start) + 1);
					my $sub_SA = substr($sseq, $rel_sa_start, ($rel_sa_end - $rel_sa_start) + 1);
					$sub_SD =~ s/-//g;
					$sub_SA =~ s/-//g;
					$sub_SD = uc($sub_SD);
					$sub_SA = uc($sub_SA);
					
					#  A subject carrying an IUPAC ambiguity code inside the window can never
					#  match an exact hash of unambiguous references, though the site itself
					#  may be perfectly ordinary.  An ambiguity code means "one of these
					#  bases", so the site is accepted when ANY resolution is a known one.
					#  Affects ~1.3% of HIV-1 genomes, almost all with a single ambiguous
					#  position; the expansion is capped so a run of codes cannot blow up.
					if (!exists $SDs{$sub_SD}) { $sub_SD = resolve_iupac($sub_SD, \%SDs) // $sub_SD; }
					if (!exists $SAs{$sub_SA}) { $sub_SA = resolve_iupac($sub_SA, \%SAs) // $sub_SA; }

					if ((exists $SDs{$sub_SD}) && (exists $SAs{$sub_SA}))
					#if ((uc($ref_SD) eq uc($sub_SD)) && (uc($ref_SA) eq uc($sub_SA)))
					{

						print STDERR  "Match found for SD and SA sites\n";
						if ($opt->seqs)
						{
							print STDERR "SD Match: $sub_SD\n";												
							print STDERR "SA Match: $sub_SA\n\n";
						}					
							
						# Calculate splice coordinates in the subject sequence.
						# Mapped through the alignment for the same reason as above.
						my $splice_left_end    = $rel_sd_last;
						my $splice_right_start = $rel_sa_first;
						
						# Ensure coordinates are valid
						$splice_left_end    = max(0, min($ali_len - 1, $splice_left_end));
						$splice_right_start = max(0, min($ali_len - 1, $splice_right_start));
						
						# Create the splice variant by extracting left and right portions
						my $left_ungapped  = substr($sseq, 0, $splice_left_end + 1);
						my $right_ungapped = substr($sseq, $splice_right_start);
						
						# Remove gaps from the sequences
						$left_ungapped  =~ s/-//g;
						$right_ungapped =~ s/-//g;
						
						# I need to translate the left and right side to check them.
						my $trans_left = &gjoseqlib::translate_seq($left_ungapped);
						
			
						if ($trans_left =~ /\*/)
						{
							warn "Stop codon detected in 5-prime matching end of splice for: $name, skipping.\n";
							print STDERR "$left_ungapped\n$trans_left\n\n"; 
							next; 
						}						
						
						# Create spliced sequence
						my $spliced_dna = $left_ungapped . $right_ungapped;
				
						# Translate sequences
						my $aa_splice = &gjoseqlib::translate_seq($spliced_dna);
				
						# Remove stop codons and downstream sequence
						$aa_splice =~ s/(\*)(.+)/$1/g;
						
						if ($opt->seqs)
						{	
							print STDERR "LEFT:\n$left_ungapped\n\nRIGHT:\n$right_ungapped\n\n"; 
							print STDERR "$aa_splice\n\n"; 
						}
						my $total_len = ((length ($aa_splice)) * 3);
						my $len_left  = length($left_ungapped); 
						my $len_right = length($right_ungapped); 
						my $cropped_len_right =  ($total_len - $len_left);					
						
						#Get genomic subject coordinates
						my (@left_tuple, @right_tuple, @loc);
						
						# Above I use "left" and "right" as terms that are relative to the
						# BLAST alignment. Since all references are in the "forward" 
						# orientation, this is fine (5'-3') for a subject on the forward strand.
						# In a reverse strand match, our notion of "left" is actually the 
						# right side and vice versa because the blast alignment is the RC. 
						# I correct for this when i build the tuple of location data for 
						# the two sections below.
						
						if ($is_reverse)
						{
							@left_tuple  = ([$sid, (($to + $len_right) - 1), $strand, $cropped_len_right]);
							@right_tuple = ([$sid, $from, $strand, $len_left]);						
							@loc = ([@right_tuple, @left_tuple]);
						}
						else
						{
							@left_tuple  = ([$sid, $from, $strand, $len_left]);
							@right_tuple = ([$sid, (($to - $len_right) + 1), $strand, $cropped_len_right]);
							@loc = ([@left_tuple, @right_tuple]);
						}
							
						
						my $feature = {
							type        => $ft,
							contig      => $sid,
							aa_sequence => $aa_splice,
							location    => $loc[0],
							product     => $anno,
							symbol      => $symbol,
							pssm        => ([["LOWVAN", "$fam.$name", $anno, "LowVan Splice Variant Feature $tool_version"]]),
						};
						push(@{$features{$ft}}, $feature)
	
					}
				}
			}
		}
	}

	my @spliced_added;
	if (%features)
	{
		foreach (keys %features)
		{
			my $type = $_; 
					
			foreach (@{$features{$type}})
			{
				my $data = $_;
				$data->{location} = unwrap_loc($data->{location});

				if ($type eq 'CDS' || $type eq 'mat_peptide')
				{
					my $p = {
						-id	                 => $genome_in->new_feature_id($type),
						-type 	             => $type,
						-location 	         => $data->{location},
						-analysis_event_id 	 => $event_id,
						-annotator           => 'LowVan Splice Variant Feature',
						-protein_translation => $data->{aa_sequence},
						-function            => $data->{product},
						-family_assignments  => $data->{pssm},
						};				
				
					if (defined $data->{symbol} && $data->{symbol} ne '') 
					{
						$p->{-alias_pairs} = [[gene => $data->{symbol}]];
					}	
					
					#  Remember the exon boundaries of what we just added, so the
					#  fragments it was assembled from can be retired below.
					push @spliced_added, { function => $data->{product},
					                       location => $data->{location} };
					$genome_in->add_feature($p);
				}
			}
		}

		#  Retire the pieces a spliced feature was assembled from.
		#
		#  Adding is the right default and is why this did not exist before:
		#  in influenza every spliced product has a DIFFERENT annotation from
		#  its unspliced parent -- M1 against M2, NS1 against NS2, PA against
		#  PA-X -- because both are real, distinct proteins. Nothing is
		#  superseded, and nothing should be removed.
		#
		#  Merhavirus is the other case. CTRV's L gene carries a 76-nt intron
		#  (Kuwata 2011), so the ordinary L profile hits the two exons as two
		#  fragments -- 1333 aa and 801 aa -- and neither is a protein. Only
		#  the 2123 aa join is. Leaving all three gives one genome three
		#  features with the same annotation, which viral_genome_quality.pl
		#  counts against copy_num and reports as "too many HSPs".
		#
		#  A fragment is recognised by sharing an exon boundary with the join
		#  AND carrying the same function: the truncated L starts exactly where
		#  exon 1 starts, the downstream piece exactly where exon 2 starts.
		#  Containment alone is not enough, because the truncated call runs
		#  past its exon into the intron to reach its stop codon.
		my @retire;
		for my $f (@{$genome_in->{features}})
		{
			next unless $f->{location} && @{$f->{location}} == 1;   # joins are not fragments
			my ($c, $st, $strand, $len) = @{$f->{location}[0]};
			for my $sp (@spliced_added)
			{
				next unless ($f->{function} // '') eq ($sp->{function} // '');
				for my $ex (@{$sp->{location}})
				{
					my ($ec, $est, $estr, $elen) = @$ex;
					next unless $c eq $ec && $strand eq $estr;
					my $end  = $strand eq '-' ? $st - $len + 1 : $st + $len - 1;
					my $eend = $estr  eq '-' ? $est - $elen + 1 : $est + $elen - 1;
					if ($st == $est || $end == $eend)
					{
						push @retire, $f->{id};
						print STDERR "\tRetiring $f->{id} ($f->{function}): a fragment of the spliced feature\n";
					}
				}
			}
		}
		my %seen_r;
		for my $fid (grep { !$seen_r{$_}++ } @retire) { $genome_in->delete_feature($fid); }

		chdir ($base);
		$genome_in->destroy_to_file($opt->output);			
	}

	else
 	{
		#handle condition where there should have been a blast match, but none was found.
		print STDERR "Splice variant features should exist for: $fam, but none were found.\n";
		chdir($base);
		$genome_in->destroy_to_file($opt->output);			
	}
 }
 
 else 
 {
 	print STDERR "No splice variant features for: $fam\n";
 	chdir($base);
 	$genome_in->destroy_to_file($opt->output);			
 }






















##########################sub multi_splice##############
#  A CDS with N introns, from a reference whose header carries N SD/SA pairs in
#  5'->3' order:   >id SD:a-b;c SA:d-e;f SD:g-h;i SA:j-k;l ...
#  The same conservation test as the one-intron path, applied at every
#  junction: each subject window must exactly match a reference window AT THE
#  SAME JUNCTION INDEX (IUPAC resolution as above). Exons are cut from the
#  alignment by column, so query gaps before a junction cannot shift a cut.
#  The product must run to a stop that lies in the LAST exon -- the N-intron
#  form of the one-intron rule that the 5' exon may carry no stop. Location is
#  one tuple per exon, the last one cropped at the stop codon.
#  Returns { aa => ..., loc => [...] } or undef.
#  Map a location found on a wrapped view (<id>__WRAP__<L>__<K>) back to the
#  contig. Wrapped position p is contig position L-K+p when p <= K, else p-K.
#  A segment that crosses the seam is split in two, kept in transcript order.
#  Segments are [contig, start, strand, len]; start is the 5' end (the HIGH
#  coordinate on the minus strand). Locations on ordinary contigs pass through.
sub unwrap_loc
{
	my ($loc) = @_;
	return $loc unless ref $loc eq 'ARRAY';
	my @out;
	for my $seg (@$loc)
	{
		my ($sid, $pos, $strand, $len) = @$seg;
		unless ($sid =~ /^(.*)__WRAP__(\d+)__(\d+)$/) { push @out, $seg; next; }
		my ($c, $L, $K) = ($1, $2, $3);
		my $m = sub { my $p = shift; return $p <= $K ? $L - $K + $p : $p - $K; };
		if ($strand eq '-')
		{
			my $lo = $pos - $len + 1;
			if ($lo > $K || $pos <= $K) { push @out, [$c, $m->($pos), $strand, $len]; next; }
			my $first = $pos - $K;                       # wrapped pos .. K+1 -> contig first..1
			push @out, [$c, $first, $strand, $first];
			push @out, [$c, $L, $strand, $len - $first]; # wrapped K .. lo -> contig L ..
		}
		else
		{
			my $hi = $pos + $len - 1;
			if ($pos > $K || $hi <= $K) { push @out, [$c, $m->($pos), $strand, $len]; next; }
			my $first = $K - $pos + 1;                   # wrapped pos .. K -> contig L-K+pos .. L
			push @out, [$c, $m->($pos), $strand, $first];
			push @out, [$c, 1, $strand, $len - $first];  # wrapped K+1 .. hi -> contig 1 ..
		}
	}
	return \@out;
}

sub multi_splice
{
	my ($pairs, $qseq, $sseq, $qfrom, $from, $to, $ali_len, $sid, $is_reverse, $strand,
	    $SDs, $SAs, $mSD, $mSA, $name, $dump) = @_;
	my @qcol;
	{
		my $qp = $qfrom - 1; my @qc = split //, $qseq;
		for my $c (0 .. $#qc) { if ($qc[$c] ne '-') { $qp++; $qcol[$qp] = $c; } }
	}
	my $map = sub { my $p = shift; return undef if $p < $qfrom || $p > $#qcol; return $qcol[$p]; };
	my $njunc = scalar(@$pairs) / 6;
	my (@cut_l, @cut_r);     # alignment column of each donor's last nt / acceptor's first nt
	for my $k (0 .. $njunc - 1)
	{
		my ($sds, $sde, $sdl, $sas, $sae, $saf) = @$pairs[6*$k .. 6*$k+5];
		my @c = map { $map->($_) } ($sds, $sde, $sdl, $sas, $sae, $saf);
		if (grep { !defined } @c)
		{
			print STDERR "Splice site ".($k+1)." falls outside the aligned region for $name, skipping.\n";
			return undef;
		}
		my $wsd = uc(substr($sseq, $c[0], $c[1] - $c[0] + 1)); $wsd =~ s/-//g;
		my $wsa = uc(substr($sseq, $c[3], $c[4] - $c[3] + 1)); $wsa =~ s/-//g;
		my ($hsd, $hsa) = $k == 0 ? ($SDs, $SAs) : ($mSD->[$k] || {}, $mSA->[$k] || {});
		$wsd = resolve_iupac($wsd, $hsd) // $wsd unless exists $hsd->{$wsd};
		$wsa = resolve_iupac($wsa, $hsa) // $wsa unless exists $hsa->{$wsa};
		unless (exists $hsd->{$wsd} && exists $hsa->{$wsa})
		{
			print STDERR "Junction ".($k+1)." of $name: SD/SA windows do not match a reference, skipping.\n";
			return undef;
		}
		push @cut_l, $c[2]; push @cut_r, $c[5];
	}
	#  exon column ranges
	my @rng = ([0, $cut_l[0]]);
	for my $k (1 .. $njunc - 1) { push @rng, [$cut_r[$k-1], $cut_l[$k]]; }
	push @rng, [$cut_r[-1], length($sseq) - 1];
	for my $r (@rng) { return undef if $r->[1] < $r->[0]; }
	my (@exon, @off);
	for my $r (@rng)
	{
		my $before = substr($sseq, 0, $r->[0]); $before =~ s/-//g;
		my $e = substr($sseq, $r->[0], $r->[1] - $r->[0] + 1); $e =~ s/-//g;
		push @exon, $e; push @off, length($before);
	}
	my $dna = join("", @exon);
	my $aa  = &gjoseqlib::translate_seq($dna);
	my $head = 0; $head += length($exon[$_]) for 0 .. $#exon - 1;
	my $stop = index($aa, '*');
	if ($stop >= 0 && 3 * $stop < $head)
	{
		warn "Stop codon before the last exon of $name, skipping.\n";
		return undef;
	}
	$aa =~ s/(\*)(.+)/$1/g;
	my $total = length($aa) * 3;
	my @loc; my $used = 0;
	for my $i (0 .. $#exon)
	{
		my $len = $i < $#exon ? length($exon[$i]) : $total - $used;
		return undef if $len <= 0;
		my $pos = $is_reverse ? $from - $off[$i] : $from + $off[$i];
		push @loc, [$sid, $pos, $strand, $len];
		$used += $len;
	}
	print STDERR "Match found for all $njunc junctions of $name\n";
	print STDERR "$aa\n" if $dump;
	return { aa => $aa, loc => \@loc };
}

##########################sub best_blastn_match_by_loc##############
# Find the best blast match(s) for a blastn json
#
#   This will return the best blastn matched sequence by location.  Only one HSP within 
#   A distance defined as > abs(alignment length) is returned per contig.  
#   (i.e., you can have more than one "best" blast match per contig, but they
#   can't overlap.  The amount of overlap could be turned into a parameter, 
#   but i just used the ali length, which seemed reasonable. 
#
#   NOTE: this reads the -db formatted json output not the -subject [fasta] formatted version. 
#   The returned JSONs are slightly different 
#
#   Relevant paramaters such as %id %coverage should be set in the blast command line options,
#   or post-processed.
#
#   usage:
#   $hash = best_blastn_match_by_loc($blastn_json);
# 
#   The returned hash reference is in the following format:
#     
#    SubjectID->{HitFrom}->{TO}->{HitTo} 
#             ->{HitFrom}->{HSEQ}->{SubjectSeq}
#             ->{HitFrom}->{QSEQ}->{QuerySeq}
#             ->{HitFrom}->{BIT}->{BitScore} 
#             ->{HitFrom}->{IDEN}->{NumIdentities}         ### need to add this
#             ->{HitFrom}->{ALI_LEN}->{Alignment_Length}   ### need to add this
#             ->{HitFrom}->{GAPS}->{gaps}
#
# 
#----------------------------------------------------------
sub best_blastn_match_by_loc
{
	my ($blast)  =  @_;
	my $matches = {};
	
	my @output = @{$blast->{BlastOutput2}};
	for my $i (0..$#output)
	{
		my @hits = @{$blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{hits}};
		for my $j (0..$#hits)
		{
			my @hsps = @{$blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{hits}->[$j]->{hsps}};
			for my $k (0..$#hsps)
			{
				my $ident     = $blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{hits}->[$j]->{hsps}->[$k]->{identity};
				my $ali_len   = $blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{hits}->[$j]->{hsps}->[$k]->{align_len};
				my $qlen      = $blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{query_len};
				my $qtitle    = $blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{query_title};
				my $gaps      = $blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{hits}->[$j]->{hsps}->[$k]->{gaps};
				my $sid       = $blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{hits}->[$j]->{description}->[0]->{title}; #was [$k]: $k is the HSP index, description is per-hit (see gist #1)
				my $hit_from  = $blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{hits}->[$j]->{hsps}->[$k]->{hit_from};
				my $bit       = $blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{hits}->[$j]->{hsps}->[$k]->{bit_score};
				my $hit_to    = $blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{hits}->[$j]->{hsps}->[$k]->{hit_to};
				my $qseq      = $blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{hits}->[$j]->{hsps}->[$k]->{qseq};
				my $hseq      = $blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{hits}->[$j]->{hsps}->[$k]->{hseq};
				my $qfrom     = $blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{hits}->[$j]->{hsps}->[$k]->{query_from};
				my $qto       = $blast->{BlastOutput2}->[$i]->{report}->{results}->{search}->{hits}->[$j]->{hsps}->[$k]->{query_to};

								
				my ($pid, $qcov);
				if ($ident && $ali_len && $qlen) # this ensures that we got search results.
				{
					# Look for a match already recorded on this contig close enough
					# (proximity < this HSP's alignment length) to be the SAME location.
					# Keyed on proximity, NOT on "is the contig seen", so a genuinely
					# separate location on an already-seen contig is kept (gist #2).
					my $near_loc;
					if (exists $matches->{$sid})
					{
						foreach my $loc (keys %{$matches->{$sid}})
						{
							if (abs($hit_from - $loc) < $ali_len)
							{
								$near_loc = $loc;
								last;
							}
						}
					}

					if (defined $near_loc)
					{
						# Overlapping location already recorded: keep the better bit score.
						if ($bit > $matches->{$sid}->{$near_loc}->{BIT})
						{
							delete $matches->{$sid}->{$near_loc};
							$matches->{$sid}->{$hit_from}->{BIT}      = $bit;
							$matches->{$sid}->{$hit_from}->{TO}       = $hit_to;
							$matches->{$sid}->{$hit_from}->{QSEQ}     = $qseq;
							$matches->{$sid}->{$hit_from}->{HSEQ}     = $hseq;
							$matches->{$sid}->{$hit_from}->{IDEN}     = $ident;
							$matches->{$sid}->{$hit_from}->{ALI_LEN}  = $ali_len;
							$matches->{$sid}->{$hit_from}->{GAPS}     = $gaps;
							$matches->{$sid}->{$hit_from}->{QTITLE}   = $qtitle;
							$matches->{$sid}->{$hit_from}->{QTO}      = $qto;
							$matches->{$sid}->{$hit_from}->{QFROM}    = $qfrom;
						}
						# else: existing match is better or equal -> discard this HSP
					}
					else
					{
						# No nearby match on this contig (unseen, or seen at a distinct
						# location): record it as a NEW entry.
						$matches->{$sid}->{$hit_from}->{BIT}      = $bit;
						$matches->{$sid}->{$hit_from}->{TO}       = $hit_to;
						$matches->{$sid}->{$hit_from}->{QSEQ}     = $qseq;
						$matches->{$sid}->{$hit_from}->{HSEQ}     = $hseq;
						$matches->{$sid}->{$hit_from}->{IDEN}     = $ident;
						$matches->{$sid}->{$hit_from}->{ALI_LEN}  = $ali_len;
						$matches->{$sid}->{$hit_from}->{GAPS}     = $gaps;
						$matches->{$sid}->{$hit_from}->{QTO}      = $qto;
						$matches->{$sid}->{$hit_from}->{QFROM}    = $qfrom;
						$matches->{$sid}->{$hit_from}->{QTITLE}   = $qtitle;
					}
				}
			}
		}
	}
	return $matches;
}


#-----------------------------------------------------------------------------
#  Reproduce blastn's -qcov_hsp_perc in perl: drop every HSP that covers less
#  than $f_cov percent of its own query. The flag is left off the command line
#  when chaining is on, because the chainer needs the HSPs the flag removes;
#  this keeps the SINGLE-HSP path seeing exactly what it saw before.
#-----------------------------------------------------------------------------
sub filter_by_qcov
{
	my ($blast, $f_cov) = @_;
	my @out;
	for my $rep (@{$blast->{BlastOutput2}})
	{
		my $search = $rep->{report}->{results}->{search};
		my $qlen = $search->{query_len} or next;
		my @hits;
		for my $hit (@{$search->{hits} || []})
		{
			my @h = grep { 100 * ($_->{query_to} - $_->{query_from} + 1) / $qlen >= $f_cov }
			        @{$hit->{hsps} || []};
			next unless @h;
			push @hits, { %$hit, hsps => \@h };
		}
		push @out, { %$rep, report => { %{$rep->{report}}, results => { %{$rep->{report}->{results}},
		             search => { %$search, hits => \@hits } } } };
	}
	return { %$blast, BlastOutput2 => \@out };
}

##########################sub chain_blastn_hsps##############
#  For wrapped features (splice_wrap): join collinear HSPs of one reference
#  on one subject strand into a single pseudo-HSP that the single-HSP code
#  and multi_splice() consume unchanged. Between two chained HSPs the
#  unaligned query bases are written as N against '-' and the unaligned
#  subject bases as '-' against N, so every column count, and therefore
#  every subject coordinate, is exact; no filler base can reach a protein
#  because a chain is accepted only when
#    - every SD/SA window position lies inside a real HSP,
#    - every exon base between the first and last HSP lies inside a real
#      HSP (unaligned query is allowed only before the first HSP and after
#      the last, as a single HSP may also leave it),
#    - exon bases covered / exon bases >= f_cov, and
#    - identities / aligned columns over the real HSPs >= f_id.
#  Returns the same structure as best_blastn_match_by_loc, one chain per
#  subject, with PID and QCOV precomputed.
#----------------------------------------------------------
sub chain_blastn_hsps
{
	my ($blast, $f_id, $f_cov, $min_hsps) = @_;
	$min_hsps = 1 unless defined $min_hsps;
	my $matches = {};
	for my $rep (@{$blast->{BlastOutput2}})
	{
		my $search = $rep->{report}->{results}->{search};
		my $qtitle = $search->{query_title};
		my $qlen   = $search->{query_len};
		my @pp = $qtitle =~ /SD:(\d+)-(\d+);(\d+) SA:(\d+)-(\d+);(\d+)/g;
		next unless @pp && $qlen;
		my (@exon, @win);
		my $st = 1;
		for (my $j = 0; $j + 5 <= $#pp; $j += 6)
		{
			push @exon, [$st, $pp[$j+2]]; $st = $pp[$j+5];
			push @win, [$pp[$j], $pp[$j+1]], [$pp[$j+3], $pp[$j+4]];
		}
		push @exon, [$st, $qlen];
		my $nexon = 0; $nexon += $_->[1] - $_->[0] + 1 for @exon;
		for my $hit (@{$search->{hits} || []})
		{
			my $sid = $hit->{description}->[0]->{title};
			my @h = grep { $_->{align_len} && 100 * $_->{identity} / $_->{align_len} >= $f_id } @{$hit->{hsps}};
			for my $rev (0, 1)
			{
				my @s = sort { $a->{query_from} <=> $b->{query_from} }
				        grep { ($_->{hit_from} > $_->{hit_to}) == $rev } @h;
				next unless @s;
				#  best collinear chain by aligned query length
				my (@best, @prev);
				for my $i (0 .. $#s)
				{
					$best[$i] = $s[$i]->{query_to} - $s[$i]->{query_from} + 1; $prev[$i] = -1;
					for my $k (0 .. $i - 1)
					{
						next unless $s[$k]->{query_to} < $s[$i]->{query_from};
						my $sgap = $rev ? $s[$k]->{hit_to} - $s[$i]->{hit_from} - 1
						                : $s[$i]->{hit_from} - $s[$k]->{hit_to} - 1;
						next if $sgap < 0 || $sgap > 60000;
						my $v = $best[$k] + $s[$i]->{query_to} - $s[$i]->{query_from} + 1;
						if ($v > $best[$i]) { $best[$i] = $v; $prev[$i] = $k; }
					}
				}
				my $end = 0; for my $i (1 .. $#s) { $end = $i if $best[$i] > $best[$end]; }
				my @c; for (my $i = $end; $i >= 0; $i = $prev[$i]) { unshift @c, $s[$i]; }
				next if scalar(@c) < $min_hsps;
				my $inside = sub { my $p = shift; for my $x (@c) { return 1 if $p >= $x->{query_from} && $p <= $x->{query_to}; } return 0; };
				my ($ok, $cov) = (1, 0);
				for my $w (@win) { for my $p ($w->[0] .. $w->[1]) { $ok = 0, last unless $inside->($p); } last unless $ok; }
				next unless $ok;
				for my $e (@exon)
				{
					for my $p ($e->[0] .. $e->[1])
					{
						if ($inside->($p)) { $cov++; }
						elsif ($p > $c[0]->{query_from} && $p < $c[-1]->{query_to}) { $ok = 0; last; }
					}
					last unless $ok;
				}
				next unless $ok;
				my ($iden, $ali, $bit) = (0, 0, 0);
				$iden += $_->{identity}, $ali += $_->{align_len}, $bit += $_->{bit_score} for @c;
				my $pid  = 100 * $iden / $ali;
				my $qcov = 100 * $cov / $nexon;
				next unless $pid >= $f_id && $qcov >= $f_cov;
				my ($q, $s) = ($c[0]->{qseq}, $c[0]->{hseq});
				for my $i (1 .. $#c)
				{
					my $qg = $c[$i]->{query_from} - $c[$i-1]->{query_to} - 1;
					my $sg = $rev ? $c[$i-1]->{hit_to} - $c[$i]->{hit_from} - 1
					              : $c[$i]->{hit_from} - $c[$i-1]->{hit_to} - 1;
					$q .= ("N" x $qg) . ("-" x $sg) . $c[$i]->{qseq};
					$s .= ("-" x $qg) . ("N" x $sg) . $c[$i]->{hseq};
				}
				my $from = $c[0]->{hit_from};
				next if $matches->{$sid} && grep { $_->{BIT} >= $bit } values %{$matches->{$sid}};
				$matches->{$sid} = { $from => {
					BIT => $bit, TO => $c[-1]->{hit_to}, QSEQ => $q, HSEQ => $s,
					IDEN => $iden, ALI_LEN => length($q), GAPS => 0, QTITLE => $qtitle,
					QFROM => $c[0]->{query_from}, QTO => $c[-1]->{query_to},
					PID => $pid, QCOV => $qcov, NHSP => scalar @c } };
			}
		}
	}
	return $matches;
}

###########################################################














#-----------------------------------------------------------------------------
#  Resolve IUPAC ambiguity codes in a motif against a hash of known motifs.
#  Returns the first resolution present in the hash, or undef.  Sequences with
#  no ambiguity return immediately, so the common path is untouched.
#-----------------------------------------------------------------------------
sub resolve_iupac
{
	my ($motif, $known) = @_;
	return undef unless defined $motif;
	return undef if $motif =~ /^[ACGT]*$/;

	my %iupac = (R => 'AG',  Y => 'CT',  S => 'GC',  W => 'AT',
	             K => 'GT',  M => 'AC',  B => 'CGT', D => 'AGT',
	             H => 'ACT', V => 'ACG', N => 'ACGT');

	my @pos = split //, $motif;
	my $combos = 1;
	for my $c (@pos)
	{
		$combos *= length($iupac{$c}) if exists $iupac{$c};
	}
	return undef if $combos > 256;    # refuse to expand a run of codes

	my @out = ('');
	for my $c (@pos)
	{
		my $choices = exists $iupac{$c} ? $iupac{$c} : $c;
		my @next;
		for my $prefix (@out)
		{
			push @next, $prefix . $_ for split //, $choices;
		}
		@out = @next;
	}
	for my $cand (@out)
	{
		return $cand if exists $known->{$cand};
	}
	return undef;
}
