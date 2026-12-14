#! /usr/bin/env perl

use strict;
use JSON::XS;
use File::Slurp;
use File::Path qw(make_path);   #  build_rps_db() creates the profile database directory
use Fcntl qw(:flock);           #  build_rps_db() takes one writer at a time
use Getopt::Long;
use Cwd;
use gjoseqlib;

my $default_data_dir = $ENV{LOWVAN_DATA_DIR} // "/home/jjdavis/bin/Viral_Annotation";

my $usage = 'annotate_by_viral_pssm.pl [options] -i subject_contig(s).fasta 

		-h   help
		-i   Input subject contigs in fasta format
		-t   Declare a temp file (d = random)
		-tax Declare a taxonomy id (D = 10239)
		-g   Genome name (D = Viruses);
		-p   Prefix for the output files (.ffn, .faa, and .tbl files)
		-s   Append sequences to the feature table (default is that they are left off)
		-ks  If a pssm match extends beyond a stop codon it will keep the entire region of the match including the stop. 
		-threads number of blast threads in the blastn and tblastn

		-min Minimum contig	length (d = 300)  # otherwise the genome is rejected
		-max Maximum contig length (d = 35000) # for reference Measles is 15,894 and Beilong is 19,212
	
		-mcb Minimum contig bitscore to enable annotation (d = 150) #otherwise the genome is rejected.

        -j   Full path to the options file in JSON format which carries data for a match (D = $default_data_dir/Viral_PSSM.json)
		-mis maximum internal stop codons a feature declaring "internal_stop" : 1
		     may read through (D = 1).  A match carrying more than this reads
		     through the first -mis of them and the gene ends at the next stop,
		     which is what happens when the profile is longer than the target
		     protein and the alignment overruns the real terminator.
		-c   Representative contigs directory (D = $default_data_dir/Viral-Rep-Contigs)
		-pssm   Base directory of PSSMs   (D = $default_data_dir/Viral-PSSMs)
	           Note that this is set up as a directory of pssms
	           right now this is hardcoded as: "virus".pssms within this directory.

	      
	   Debug parms (turns off output file generation)
	   	-tmp keep temp dir
		-no  no output files generated, to be used in conjunction with one of the following:
		    -dna print only genes to STDOUT 
		    -aa print proteins to STDOUT
		    -tbl print only feature table to STDOUT
		    -ctbl [file name] concatenate table results to a file (for use with many genomes)


 	## Output Table columns are the following:
 			0	genome_id	
 			1	genome_name	
 			2	accession (original contig id)
 			3	annotation_source (always LV)	
 			4	feature_type	
 			5	a made up feature id	
 			6	gene symbol	
 			7	start	
 			8	end	
 			9	strand	
 			10	na_length	
 			11	annotation taxon
 			12	closest genome
 			13	closest genome bit score (BLASTn of contigs)
 			14  closest genome id(s)
 			15  closest genome name
 			16	PSSM
 			17	NT sequence (if -s append sequences)	
 			18	AA sequence (if -s append sequences)
';

my ($help, $opt_file, $contig_file, $tmp, $tax, $keep_stop, $genome_name, $cdir, $pdir, $keep_temp, $min_len, $max_len, $aa_only, $dna_only, $tbl_only, $no_out, $ctbl, $prefix, $append_seqs, $threads, $min_contig_bit, $max_internal_stops);

my $opts = GetOptions( 'h'         => \$help,
                       'tmp'       => \$keep_temp,
                       'no'        => \$no_out,
                       'aa'        => \$aa_only,
                       'dna'       => \$dna_only,
                       'tbl'       => \$tbl_only,
                       'ctbl=s'    => \$ctbl,
                       'i=s'       => \$contig_file,
                       'tax=s'     => \$tax,
                       'threads=s' => \$threads,
                       't=s'       => \$tmp,
                       'g=s'       => \$genome_name,
                       'c=s'       => \$cdir,
                       'pssm=s'    => \$pdir,
                       'min=s'     => \$min_len,
                       'max=s'     => \$max_len,
                       'mcb=f'     => \$min_contig_bit,
                       'j=s'       => \$opt_file,
                       'ks'        => \$keep_stop,
                       'mis=i'     => \$max_internal_stops,
                       'p=s'       => \$prefix,
                       's'         => \$append_seqs); 

if ($help){die "$usage\n";}
unless ($contig_file ){die "must declare an input subject file with -i \n\n$usage\n";}

# Name the Temp file:
# generates a random 20 digit string of 0-9a-f
unless ($tmp){$tmp .= sprintf("%x", rand 16) for 1..20;}
#  Remember whether the caller named these before the defaults land on them,
#  so the JSON-derived widening below can leave an explicit -min/-max alone.
my $min_given = defined $min_len;
my $max_given = defined $max_len;
unless ($min_len){$min_len = 300; }
unless ($max_len){$max_len = 35000; }
unless ($min_contig_bit){$min_contig_bit = 150;}

#  How many internal stop codons a feature declaring "internal_stop" : 1 may
#  carry and still be read through.  One is the biology: alphavirus nsP3
#  carries an opal (UGA) six codons before its C-terminus, read through by a
#  near-cognate tRNA in about 10% of translation events to yield full-length
#  nsP3 and nsP4.  Two or more is not.  Readthrough is ~10% PER STOP, so two
#  stops put the full-length product at ~1% and a hundred at 10^-100 -- the
#  product stops existing long before the count gets interesting, which is why
#  this cap rests on translation kinetics rather than on a judgement about data
#  quality.  Measured on Togaviridae: across 386 near-complete exemplars the
#  largest legitimate count is 1 and the smallest illegitimate one is 2, with
#  the broken population running 2..107 stops.
unless (defined $max_internal_stops){$max_internal_stops = 1;}
unless ($tax){$tax = "10239"; }
unless ($genome_name){$genome_name = "Viruses"; }
unless ($prefix){$prefix = "Viral_Annotation";}
unless ($cdir){$cdir = "$default_data_dir/Viral-Rep-Contigs"; }
unless ($pdir){$pdir = "$default_data_dir/Viral-PSSMs"; }
unless ($opt_file){$opt_file = "$default_data_dir/Viral_PSSM.json"; }
#  BLAST THREADS.  The default stays 8 so nothing that relied on it changes,
#  but it is now settable from the environment, because 8 is the wrong number
#  whenever this script is run many-at-once.
#
#  The taxon driver (New-annotate-viral-taxon.pl) parallelises OVER GENOMES and
#  never passes -threads down, so each of its workers silently asks for 8.  Four
#  modules x three genome workers x eight threads is 96 threads on a ten-core
#  box: measured load average 22-39, with the work going slower, not faster.
#
#  And the threads buy almost nothing on the rpstblastn path that now does the
#  profile search.  Measured on one HSV-1 genome against 955 profiles
#  (logs/tune2.log): 1 thread 138.9 s, 2 threads 136.4 s, 4 threads 135.8 s,
#  8 threads 134.5 s -- a 3.2% gain for eight times the cores.  rpstblastn
#  parallelises across database volumes, and the profile DB is one volume.
#
#  So: parallelise across GENOMES, and leave each BLAST single-threaded.
unless ($threads){
    $threads = $ENV{LOWVAN_BLAST_THREADS} ? $ENV{LOWVAN_BLAST_THREADS} : 8;
}


## This is the json file with all of the protein-specific information for 
## Customizing the annotation.
open (IN, "<$opt_file"), or die "Cant find JSON options file, use -opt\n"; 
my $options = decode_json(scalar read_file(\*IN));
close IN;

#
#  WIDEN the contig-length gate to what the JSON actually declares.
#
#  The length check below runs BEFORE routing, so a genome outside these
#  bounds is never offered to any module -- it is not "unrouted", it was
#  never looked at. The defaults above (300 / 35000) are constants with no
#  relation to the installed modules.
#
#  Measured on Adenoviridae, 3 Nov 2026: the family-wide coverage sweep
#  reported "587 exemplars | 290 routed | 297 UNROUTED (50.6%)". Every one of
#  the 297 had died here at 35000. Among them was 10535.479 -- the genome
#  Mastadenovirus.1.dna was BUILT FROM, which cannot fail to route. That is
#  what gave it away; a plain 50% miss rate reads as a routing problem and
#  would have been chased in the rep contigs for a long time.
#
#  Only ever WIDENS, and never overrides an explicit -min/-max. A taxon whose
#  declared bounds sit inside the defaults keeps the defaults, so nothing that
#  used to be annotated stops being annotated. Per-module length judgements
#  belong in viral_genome_quality.pl, after routing, where they surface as
#  "Contig is too short/long" against that module's own segment bounds.
#
for my $mod (values %$options)
{
	next unless ref $mod eq 'HASH' && ref $mod->{segments} eq 'HASH';
	for my $seg (values %{$mod->{segments}})
	{
		next unless ref $seg eq 'HASH';
		if (!$max_given && $seg->{max_len} && $seg->{max_len} > $max_len)
			{$max_len = $seg->{max_len};}
		if (!$min_given && $seg->{min_len} && $seg->{min_len} < $min_len)
			{$min_len = $seg->{min_len};}
	}
}


# Version the Genome (another random alpha numeric)
my $version;
{$version .= sprintf("%x", rand 16) for 1..6;}  ## 11M combos

# Open file handles for the outputs

unless($no_out)
{
	if ($prefix)
	{
		open (AA,  ">$prefix.faa");
		open (DNA, ">$prefix.ffn");
		open (TBL, ">$prefix.feature.tbl");
	}
	else
	{
		open (AA, ">$tax.$version.faa");
		open (DNA, ">$tax.$version.ffn");
		open (TBL, ">$tax.$version.feature.tbl");
	}
}

if ($ctbl)
{
	open(CTBL, ">>", "$ctbl")  
}

# Make a hash out of the subject contigs
open (IN, "<$contig_file");
my @seqs = &gjoseqlib::read_fasta(\*IN);
close IN;

# Make sure it falls within the min and max contig length.
# Count up the size so that it can handle multiple contigs.
my $len = 0;
my %contigH;
my @contig_order;
for my $i (0..$#seqs)
{
	$contigH{$seqs[$i][0]} = uc ($seqs[$i][2]);
	$len += length($seqs[$i][2]);
	push @contig_order, $seqs[$i][0];
}
if (($len < $min_len) || ($len > $max_len))
{
	die "Unexpected input genome size equal to: $len\nMin = $min_len\tMax = $max_len\n";	
}	

# Make the temp dir.
my $base = getcwd;
mkdir ($tmp); 
system "cp $contig_file $tmp";
my $s_file = $contig_file;
$s_file =~ s/.+\///g; 

chdir ($tmp);
system "makeblastdb -dbtype nucl -in $s_file >/dev/null";


#   Select the correct species based on the contig blastN
#   If this begins to break down, new reference contigs can be added to the directory
#   Formatting them as genus.version.dna

opendir (DIR, "$cdir");
my @reps = sort grep{$_ !~ /^\./}readdir(DIR);   # sort: reproducible reference pick on ties (gist #19)
closedir(DIR);

my $best_contig_bit = 0;
my $best_virus_match;
my $best_rep;

#  ---- batch routing -------------------------------------------------------
#
#  Routing below runs ONE blastn per reference file per genome. With 161
#  references that is 161 process launches to pick one module, and over a
#  coverage audit of 7,916 genomes it is 1.27 million launches for a step that
#  compares the same 161 sequences against each genome. Measured on a 10-core
#  Mac, 30 Nov 2026, mid-audit: routing and feature-calling split wall time
#  about 50/50 at load 18, with 30% of all CPU in the kernel -- fork and
#  teardown, not alignment.
#
#  If the reference directory holds .routing_batch.fasta -- every reference
#  sequence renamed to the FILE it came from -- the same comparison is one
#  blastn. The winner is unchanged, and not approximately: a bit score is a
#  property of one query-subject alignment and does not depend on what else is
#  in the query file, and blastn computes each query's e-value from that
#  query's own length, so the -evalue 0.5 cut falls in the same place too. The
#  only thing that changes is how many processes it takes to learn it.
#
#  $best_rep must stay a FILENAME: it is reported in the feature table and is
#  the key into close_genomes. That is why the batch file carries filenames as
#  sequence ids rather than the reference's own accession.
#
#  Absent the batch file this is skipped entirely and the per-file loop runs,
#  so an un-migrated repo behaves exactly as before.
my $batch_q = "$cdir/.routing_batch.fasta";
if (-s $batch_q)
{
	open (IN, "blastn -query $batch_q -subject $s_file -evalue 0.5 -reward 2 -penalty -3 -word_size 11 -outfmt '6 qseqid bitscore' -soft_masking false -num_threads $threads 2>/dev/null |") or die "Could not run batch blastn: $!";
	my %bit;
	while (<IN>)
	{
		chomp;
		my ($q, $b) = split /\t/;
		next unless defined $b;
		$bit{$q} = $b if !exists $bit{$q} || $b > $bit{$q};
	}
	close IN;

	#  Walk @reps rather than %bit so ties break on the same sorted filename
	#  order the per-file loop uses, and so a reference with no hit is simply
	#  absent instead of scoring zero.
	foreach my $rep (@reps)
	{
		next unless exists $bit{$rep};
		unless ($bit{$rep} < $best_contig_bit)
		{
			$best_contig_bit  = $bit{$rep};
			$best_rep         = $rep;
			$best_virus_match = $rep;
			$best_virus_match =~ s/\..+//g;
		}
	}
	@reps = ();   # the per-file loop below has nothing left to do
}
#  --------------------------------------------------------------------------

foreach (@reps)
{
	my $rep = $_;
	my $virus = $_;
	$virus =~ s/\..+//g; 
	
	my $rep_file = "$cdir/$rep";

	#  Routing reads EVERY reference contig in the directory, so one unreadable
	#  or empty file used to abort the whole annotation: blastn wrote nothing and
	#  decode_json died on the empty string, losing the genome rather than that
	#  one reference. Cloud-synced checkouts make this routine -- a file that has
	#  not materialised reads as empty with no error. Skip the reference and keep
	#  routing against the rest.
	unless (-s $rep_file)
	{
		warn "Reference contig $rep is missing or empty -- skipping it.\n";
		next;
	}

	open (IN, "blastn -query $rep_file -subject $s_file -evalue 0.5 -reward 2 -penalty -3 -word_size 11 -outfmt 15 -soft_masking false -num_threads $threads 2>/dev/null |") or die "Could not run blastn: $!";
	my $raw_blastn = scalar read_file(\*IN);
	close IN;

	my $blastn = eval { decode_json($raw_blastn) };
	if ($@ || !$blastn)
	{
		warn "BLASTn produced no usable output for reference $rep -- skipping it.\n";
		next;
	}

	my $match_bit = get_blastn_bit($blastn);
	unless ($match_bit < $best_contig_bit)
	{
		$best_contig_bit = $match_bit;
		$best_virus_match = $virus;
		$best_rep = $rep;
	}
}	

# here we make it fail gracefully if we don't enounter a reference genome with a high 
# enough blastn bit score.

if ($best_contig_bit < $min_contig_bit) {
    print STDERR "No matching reference contigs with bit score greater than $min_contig_bit\n";
    exit(1);
}



#get closest genome data
my $best_rep_ids   = $options->{$best_virus_match}->{close_genomes}->{$best_rep}->{genome_ids};
my $best_rep_name  = $options->{$best_virus_match}->{close_genomes}->{$best_rep}->{genome_name};







my $virus = $best_virus_match;	
print STDERR "-----------------------\nMatching $virus\tBit = $best_contig_bit\n-----------------------\n"; 
#
#  CIRCULAR REPLICONS
#  ------------------
#  A circular genome is deposited as the loop cut at one arbitrary point, so a
#  CDS lying across that cut is split in two: part at the end of the contig,
#  part at the start. tblastn then sees two partial hits, neither of which
#  clears bit_cutoff, and the feature is lost. GenBank writes these as a join
#  -- HM153811, hepatitis B polymerase, is join(2307..3215,1..1623).
#
#  Measured on 400 near-full-length HBV deposits (17 Oct 2026): polymerase
#  wraps the origin in 97.2%, large envelope in 100%. HBV coding density is
#  98.1% and the longest non-coding window is 62 nt, so there is no good place
#  to cut and no better set of records to pick. The wrap is intrinsic.
#
#  The fix is to search a DOUBLED contig. A feature crossing the cut then
#  appears whole, in order, in the middle of the doubled sequence, and every
#  step below -- scan_to_stop_codon, scan_to_met_start, DNA_subseq,
#  translation -- works unchanged, because nothing about the doubled sequence
#  is circular any more. Coordinates past the true length are folded back into
#  two-part join locations by fold_circular_features.pl, the last stage of the
#  GTO pipeline. The flat feature table this script writes stays in DOUBLED
#  coordinates: it has one start and one stop per row and cannot express a
#  join, and it does not need to.
#
#  This can only happen HERE, after routing. replicon_geometry is a property
#  of the module and the module is not known until the blastn above has run,
#  which is also why the BLAST database has to be rebuilt.
#
#  TWO GATES, and the second is the one doing the real safety work:
#    1. EVERY segment of the module must declare replicon_geometry circular.
#       A module mixing circular and linear segments is refused rather than
#       guessed at, because this script never assigns contigs to named
#       segments -- that happens in viral_genome_quality.pl -- so there is
#       nothing here that could tell which contig to double.
#    2. The contig's length must fall inside the module's declared segment
#       bounds. A PARTIAL CONTIG IS NOT A CIRCLE: doubling a fragment creates
#       a junction that never existed in the virus and invites a wholly
#       invented feature across it.
#
my %circular_len;
{
	my $segs = $options->{$virus}->{segments};
	if (ref $segs eq 'HASH' && keys %$segs)
	{
		my @geo    = map { lc($segs->{$_}->{replicon_geometry} // 'linear') } sort keys %$segs;
		my $n_circ = grep { $_ eq 'circular' } @geo;

		if ($n_circ && $n_circ < @geo)
		{
			warn "$virus mixes circular and linear segments; NOT doubling any contig. ",
			     "Per-contig segment assignment does not exist in this script, so there ",
			     "is no way to tell which contig is the circular one.\n";
		}
		elsif ($n_circ)
		{
			#  Union of the declared bounds. For a monopartite replicon -- which
			#  is every circular family in scope -- this is just that segment's
			#  own min_len/max_len.
			my ($seg_min, $seg_max);
			for my $s (values %$segs)
			{
				next unless ref $s eq 'HASH';
				$seg_min = $s->{min_len} if $s->{min_len} && (!defined $seg_min || $s->{min_len} < $seg_min);
				$seg_max = $s->{max_len} if $s->{max_len} && (!defined $seg_max || $s->{max_len} > $seg_max);
			}

			for my $c (@contig_order)
			{
				my $clen = length $contigH{$c};

				if (defined $seg_min && $clen < $seg_min)
				{
					warn "Contig $c is $clen nt, below $virus segment min_len $seg_min -- ",
					     "treating as a partial contig, not a circle; not doubling it.\n";
					next;
				}
				if (defined $seg_max && $clen > $seg_max)
				{
					#  A head-to-tail dimer lands here: HBV is commonly deposited
					#  as a 1.3-mer or 2-mer construct, and doubling one would
					#  report every gene twice.
					warn "Contig $c is $clen nt, above $virus segment max_len $seg_max -- ",
					     "not a single circle (a tandem multimer looks like this); not doubling it.\n";
					next;
				}

				$circular_len{$c} = $clen;
				$contigH{$c} .= $contigH{$c};
				print STDERR "Circular replicon: doubled contig $c for annotation ",
				             "($clen nt -> ", length($contigH{$c}), " nt)\n";
			}

			if (%circular_len)
			{
				open (my $DF, ">", $s_file) or die "Cannot rewrite $s_file with doubled contigs: $!";
				print $DF ">$_\n$contigH{$_}\n" for @contig_order;
				close $DF;
				system "makeblastdb -dbtype nucl -in $s_file >/dev/null";
			}
		}
	}
}

opendir (DIR, "$pdir/$virus.pssms");
my @pssm_dirs = sort grep{$_ !~ /^\./}readdir(DIR);  # reads the directory of PSSM dirs (sorted: gist #19)
closedir(DIR);

my @all_seqs;
my %positions;
#my ($upstream_ext, $downstream_ext, $keep_stop, $bit_cutoff, $cov_cutoff);

#######################################################################
#  ONE SEARCH PER MODULE INSTEAD OF ONE PER PROFILE
#
#  The loop below used to run `tblastn -in_pssm` once per profile file: a separate
#  process that starts up, opens the subject database, reads the contigs and spawns
#  -num_threads workers, to search ONE profile. On a 5 kb polyomavirus with 77 profiles
#  that overhead is invisible. On Cytomegalovirus it is the run: ~1,500 profiles x a
#  236 kb genome x 5,649 genomes.
#
#  A LowVan .pssm file is already an ASN.1 PssmWithParameters -- byte-for-byte what
#  makeprofiledb consumes as a .smp. Nothing is rebuilt, re-scored or re-derived. The
#  only obstacle is the identifier: psiblast writes `local str "1"` into every profile,
#  so all of them would collide in one database. build_rps_db() rewrites that one line
#  to the profile's own name and copies every other byte, so the matrix, the query, the
#  length and the Karlin-Altschul parameters are untouched and the scores are the same
#  numbers tblastn produced.
#
#  The .pssms directory on disk does not change. The database is a derived index built
#  beside it, once, and reused by every later genome.
#
#  -comp_based_stats 0 is MANDATORY, not tuning: LowVan profiles carry no frequency
#  ratios, so rpstblastn refuses to run with its default. It changes nothing -- tblastn
#  on the same profiles returns identical scores under 0, 1 and 2, because the scores
#  come from the PSSM.
#
#  -max_target_seqs MUST be the profile count. Its default is 500. In the old loop the
#  genome was the SUBJECT and each profile its own query, so the cap never bound. Here
#  the genome is ONE query and every profile is a subject, so the cap decides how many
#  PROFILES may be reported at all. At 808 Hepaciviridae profiles the default silently
#  dropped NS4A (113 bits) and P7 (144) -- two whole features, no error, nothing in the
#  log. Raising -evalue does not recover them. A fixed number is a landmine; count them.
#######################################################################
my $use_rps = 1;
$use_rps = 0 if $ENV{LOWVAN_NO_RPS};      #  escape hatch: force the old per-profile loop
my %rps_hits;                             #  "FEATURE/profile_stem" => the hits for that profile

sub build_rps_db
{
	my ($pssm_root, $out) = @_;
	my @smp;
	opendir(my $D, $pssm_root) or return (undef, 0);
	for my $feat (sort grep { !/^\./ } readdir($D))
	{
		next unless -d "$pssm_root/$feat";
		opendir(my $F, "$pssm_root/$feat") or next;
		for my $f (sort grep { !/^\./ } readdir($F))
		{
			next unless -f "$pssm_root/$feat/$f";
			(my $stem = $f) =~ s/\.pssm$//;
			push @smp, ["$feat/$stem", "$pssm_root/$feat/$f"];
		}
		closedir($F);
	}
	closedir($D);
	return (undef, 0) unless @smp;

	#  ONE WRITER.  The audit runs many copies of this script at once, and every module's
	#  database is shared (the per-module repos symlink one Viral-PSSMs/).  When the
	#  Cytomegalovirus profiles were edited on 9 Dec 2026, eight copies all found the
	#  index stale and rebuilt it into the same files together.  The result was a
	#  99 MB db.rps where a clean build is 14 MB.  On some genomes rpstblastn climbed to
	#  7-13 GB and crashed, and enough of them at once ran the 32 GB laptop out of
	#  memory.  On the rest it returned 97 hits from 16 profiles where the clean index
	#  gives 2,497 from 367, with no error.  The lock covers the check AND the
	#  build, so a copy that waited re-reads the timestamps and finds the index fresh.
	#  It is released when $LOCK goes out of scope, i.e. on every return below.
	open(my $LOCK, ">>", "$out.lock") or die "Could not open lock $out.lock: $!";
	flock($LOCK, LOCK_EX)             or die "Could not lock $out.lock: $!";

	#  Rebuild only when the database is missing or older than the profiles, so a module
	#  whose profiles are edited cannot keep being searched through a stale index.
	my $db_time = (-f "$out/db.rps") ? (stat("$out/db.rps"))[9] : 0;
	my $newest  = 0;
	for (@smp) { my $t = (stat($_->[1]))[9]; $newest = $t if $t > $newest; }
	#  ...and when the SET of profiles changed. mtime alone misses a retired profile
	#  (nothing is newer, so the index keeps searching a profile that no longer
	#  exists) and a profile copied in with its old timestamp (cp -p). profiles.pn
	#  lists exactly what the index was built from, so compare against it.
	my $same_set = 0;
	if ($db_time && open(my $OLD, "<", "$out/profiles.pn"))
	{
		#  Compare file NAMES, not paths: one index is reached through several repo
		#  paths (VA_x and its VA_x_only_<M> symlink views), and a path compare
		#  would rebuild it every time the caller changed.
		my @old = sort map { chomp; s|.*/||; $_ } <$OLD>;
		close $OLD;
		my @now = sort map { (my $safe = $_->[0]) =~ s|/|~|g; "$safe.smp" } @smp;
		$same_set = ("@old" eq "@now") ? 1 : 0;
	}
	return ("$out/db", scalar @smp) if $db_time && $db_time >= $newest && $same_set;

	make_path($out);
	open(my $PN, ">", "$out/profiles.pn") or die "Could not write $out/profiles.pn: $!";
	for my $s (@smp)
	{
		(my $safe = $s->[0]) =~ s|/|~|g;
		my $dst = "$out/$safe.smp";
		open(my $IN,  "<", $s->[1]) or die "Could not read $s->[1]: $!";
		open(my $OUT, ">", $dst)    or die "Could not write $dst: $!";
		my $done = 0;
		while (my $line = <$IN>)
		{
			if (!$done && $line =~ /^(\s*local str )"[^"]*"(,?)\s*$/)
			{
				print $OUT qq{$1"$s->[0]"$2\n};
				$done = 1;
			}
			else { print $OUT $line; }
		}
		close $IN; close $OUT;
		die "No `local str` line in $s->[1] -- not a PssmWithParameters?\n" unless $done;
		print $PN "$dst\n";
	}
	close $PN;
	my $rc = system("makeprofiledb -in $out/profiles.pn -out $out/db -dbtype rps > $out/makeprofiledb.log 2>&1");
	die "makeprofiledb failed; see $out/makeprofiledb.log\n" if $rc != 0;
	return ("$out/db", scalar @smp);
}

if ($use_rps)
{
	my ($db, $nprof) = build_rps_db("$pdir/$virus.pssms", "$pdir/$virus.rps");
	if ($db)
	{
		print STDERR "\tRPS: one rpstblastn over $nprof profiles ($db)\n";
		open(my $R, "rpstblastn -query $s_file -db $db -seg no -comp_based_stats 0 "
		          . "-max_target_seqs $nprof -num_threads $threads -outfmt 15 |")
			or die "Could not run rpstblastn: $!";
		my $raw = scalar read_file($R);
		close $R;
		my $rps = eval { decode_json($raw) };
		die "rpstblastn produced no parsable JSON\n" if $@ || !$rps;

		#  THE GENOME AND THE PROFILE SWAP SIDES.
		#
		#  Under `tblastn -in_pssm` the profile is the QUERY and the genome the SUBJECT.
		#  Under rpstblastn the genome is the QUERY and every profile a SUBJECT. Each
		#  field matching_tblastn_hsps_json() reads has an exact counterpart, so that
		#  parser is left alone and the result is reshaped into what it already expects:
		#
		#      contig title      <- search.query_title        (was hits[k].description)
		#      hsp.hit_from/to   <- hsp.query_from/query_to   (genome coordinates)
		#      hsp.hit_frame     <- hsp.query_frame
		#      hsp.hseq          <- hsp.qseq   (translated genome AA, carrying '*')
		#      hsp.query_from/to <- hsp.hit_from/hit_to       (profile coordinates)
		#      search.query_len  <- hits[k].len               (coverage denominator)
		#
		#  hseq <- qseq is the one that matters most: LowVan ranks profiles on the best
		#  STOP-FREE bit and honours internal_stop, so the '*' has to survive. It does --
		#  an in-frame TAA planted at VP1 residue 200 gave tblastn and rpstblastn the
		#  same 841 bits, the same coordinates, and one '*' in the same column.
		for my $out (@{$rps->{BlastOutput2}})
		{
			my $search = $out->{report}->{results}->{search} or next;
			my $contig = $search->{query_title} || $search->{query_id};
			for my $hit (@{$search->{hits} || []})
			{
				my $name = $hit->{description}->[0]->{id};
				next unless defined $name;
				my @hsps;
				for my $h (@{$hit->{hsps} || []})
				{
					push @hsps, {
						bit_score  => $h->{bit_score},
						hseq       => $h->{qseq},
						hit_from   => $h->{query_from},
						hit_to     => $h->{query_to},
						hit_frame  => $h->{query_frame},
						query_from => $h->{hit_from},
						query_to   => $h->{hit_to},
						align_len  => $h->{align_len},
						evalue     => $h->{evalue},
						num        => $h->{num},
					};
				}
				next unless @hsps;
				#  One "hit" per contig, exactly as tblastn splits a multi-contig subject.
				push @{$rps_hits{$name}}, { description => [{ title => $contig }],
				                            hsps        => \@hsps,
				                            _qlen       => $hit->{len} };
			}
		}
	}
	else
	{
		print STDERR "\tRPS: no profiles under $pdir/$virus.pssms; using the per-profile loop\n";
		$use_rps = 0;
	}
}

#  Hand matching_tblastn_hsps_json() the structure it already parses.
sub rps_blast_for
{
	my ($name) = @_;
	my $hits = $rps_hits{$name};
	#  A profile with no hit is not an error: the old loop ran tblastn and got nothing
	#  back, and the caller treats a zero bit as "no feature here". Return an empty but
	#  well-formed report so both paths reach that branch the same way.
	my $qlen = ($hits && @$hits) ? $hits->[0]->{_qlen} : 0;
	return { BlastOutput2 => [ { report => { results => { iterations => [ {
	           iter_num => 1,
	           search   => {
	               query_len => $qlen,
	               hits      => [ map { { description => $_->{description}, hsps => $_->{hsps} } }
	                              @{$hits || []} ],
	           },
	         } ] } } } ] };
}

my $non_pssm_feat = {};
foreach (@pssm_dirs)  #Each PSSM dir contains one or more PSSMs for a given homolog
{
	my $pssmdir = $_; 
	opendir (DIR, "$pdir/$virus.pssms/$pssmdir");
	my @pssm_files = sort grep{$_ !~ /^\./}readdir(DIR); # gets the pssms (sorted: gist #19)
	closedir(DIR);

	# retrieve the protein specific options for the corresponding PSSM.
	unless ($options->{$virus}->{features}->{$pssmdir})
	{
		print STDERR "No data in JSON file for VIRUS: $virus\tPSSM: $pssmdir\n"; 
		next;
	}
	my $upstream_ext   = $options->{$virus}->{features}->{$pssmdir}->{upstream_ext};
	my $downstream_ext = $options->{$virus}->{features}->{$pssmdir}->{downstream_ext};
	my $bit_cutoff     = $options->{$virus}->{features}->{$pssmdir}->{bit_cutoff};
	my $cov_cutoff     = $options->{$virus}->{features}->{$pssmdir}->{coverage_cutoff};
	my $start_to_met   = $options->{$virus}->{features}->{$pssmdir}->{start_to_met};
	my $require_met    = $options->{$virus}->{features}->{$pssmdir}->{require_met_start};
	#  internal_stop : 1 keeps a single internal stop in the called feature
	#  rather than cropping there.  Absent or 0 is the old behaviour.  The
	#  global -ks remains as a debug override that forces it on everywhere.
	my $internal_stop  = $options->{$virus}->{features}->{$pssmdir}->{internal_stop};
	#  Used only as a plausibility test on read-through termination below.
	my $feat_min_len   = $options->{$virus}->{features}->{$pssmdir}->{min_len};
	my $feature_type   = $options->{$virus}->{features}->{$pssmdir}->{feature_type};
	my $anno           = $options->{$virus}->{features}->{$pssmdir}->{anno};
	my $symbol         = $options->{$virus}->{features}->{$pssmdir}->{gene_symbol};
		
	print STDERR "\t$virus\t$pssmdir\t$anno\tbit\t$bit_cutoff\tcov\t$cov_cutoff\tinternal_stop\t${\($internal_stop // 0)}\tupstream_ext\t$upstream_ext\tdownstream_ext\t$downstream_ext\n"; 		

	#   Select the best pssm per protein
	#   If this begins to break down, new reference pssms can be added to the 
	#   "Taxon.pssms/protein/"   directory
	#   Adding more pssms should theoretically improve the accuracy

	my ($best_pssm, $best_results, $pssm_name);
	my $best_bit = 0;
	my $best_clean_bit = 0;

	foreach (@pssm_files)  ##  <---- This is where I would need to lookup the rules for each protein
	{		
		my $pssm_file = "$pdir/$virus.pssms/$pssmdir/$_";
		my $name = $_;
		my $pssm_blast;
		if ($use_rps)
		{
			#  Already searched, once, for the whole module. Same profile, same scores.
			(my $stem = $name) =~ s/\.pssm$//;
			$pssm_blast = rps_blast_for("$pssmdir/$stem");
		}
		else
		{
			open (IN, "tblastn -outfmt 15 -db $s_file -in_pssm $pssm_file -seg no -num_threads $threads |") or die "Could not run tblastn: $!";
			$pssm_blast = decode_json(scalar read_file(\*IN));
			close IN;
		}

		my  ($results, $hsp_best_bit, $hsp_clean_bit) = matching_tblastn_hsps_json($pssm_blast, $bit_cutoff, $cov_cutoff,
		                                                                           ($keep_stop || $internal_stop) ? 1 : 0);
		print STDERR "\t$name\t$hsp_best_bit\tstop-free $hsp_clean_bit\n"; 

		#  Strictly greater, and never accept a zero.
		#
		#  This was "unless ($hsp_best_bit < $best_bit)", which is TRUE when
		#  both are zero -- so a profile that matched nothing still became
		#  $best_pssm, and because every later zero also passed, the LAST
		#  profile in the directory won. The feature then went downstream with
		#  $best_bit 0 and an empty result set, and
		#  print_alignment_as_fasta died with "Bad sequence entry".
		#
		#  Seen on 11292.18743 (Alpharhabdovirinae): UNC5 through UNC9 each
		#  scored 0, each was "Chosen", and the run produced no output at all
		#  -- one genome in 1356. UNC9 was blamed only for being last.
		#  Rank on the best STOP-FREE bit first, then on the overall bit, so a
		#  profile whose top HSP runs through a stop (and would be cropped
		#  away) cannot displace one that delivers an intact call. See
		#  matching_tblastn_hsps_json. Strictly greater, never a zero.
		if ($hsp_best_bit > 0
		    && (($hsp_clean_bit > $best_clean_bit)
		        || ($hsp_clean_bit == $best_clean_bit && $hsp_best_bit > $best_bit)))
		{
			$best_clean_bit = $hsp_clean_bit;
			$best_bit = $hsp_best_bit;
			$best_pssm = $name;
			$best_results = $results;
		}
	}
	#  No profile in this directory hit anything: there is no feature here.
	#  Skip rather than carrying an undefined profile and an empty result set
	#  into the extraction below.
	unless (defined $best_pssm && $best_bit > 0 && ref $best_results eq 'ARRAY')
	{
		print STDERR "\n\tNo profile above threshold; skipping this feature\n\n";
		next;
	}
	print STDERR "\n\tChoosing $best_pssm\t$best_bit\n\n"; 
	#  Nothing cleared threshold for this feature on this genome. Say so and
	#  move on rather than dereferencing an undef result set: with the empty-list
	#  writer guards already in place a genome that routes and matches nothing is
	#  a legitimate empty result, and this is the last place it could still die.
	unless (defined $best_pssm && $best_results)
	{
		print STDERR "\n\tNo profile cleared threshold for $pssmdir on this genome\n\n";
		next;
	}
	my $nhsps = scalar @$best_results;
	for my $i (0..($nhsps -1))
	{		
		my $contig = $best_results->[$i]->{contig};
		$contig =~ s/\s.+//g;								
		my $hseq = $best_results->[$i]->{hseq};
		$hseq =~ s/\-//g; # eliminate alignment gaps in hit seq
			
		print STDERR "\t$contig\t$anno\t$best_results->[$i]->{hit_from}\t$best_results->[$i]->{hit_to}\t$best_results->[$i]->{frame}\t$best_results->[$i]->{bit}\n";

		## Okay, Now we need to find our features.
	
	
		# lookup DNA Coordinates
		my ($from, $to);
		my $strand = "+";
		if ($best_results->[$i]->{frame} < 0)
		{
			$from = $best_results->[$i]->{hit_to};
			$to   = $best_results->[$i]->{hit_from};
			$strand = "-";
		}
		else
		{
			$from = $best_results->[$i]->{hit_from};
			$to   = $best_results->[$i]->{hit_to};
		}

		###  $from and $to are the coordinates of the protein from the blast without the stop codon.
		###  The end extension loop below, scans in the 3' direction for the next stop codon.
		###  if $downstream_ext is declared,  it will get new gene coordinates with the stop
		###  codon being included in the gene coordinates by convention. 		

		#  Decide once whether this match's internal stop(s) are to be kept.
		#  $readthrough gates BOTH the crop below and the scan-to-stop above it:
		#  the scan is suppressed by a stop in the hit precisely because a stop
		#  normally means a broken match, and when internal_stop says otherwise
		#  that suppression must not fire or the feature ends at the HSP edge
		#  instead of at its real stop codon.
		my $n_stops = ($hseq =~ tr/\*//);
		my $readthrough = 0;
		my $terminate_at;     # 0-based residue index of the stop that ends the gene
		if ($n_stops)
		{
			if ($keep_stop)                                     { $readthrough = 1; }
			elsif ($internal_stop && $n_stops <= $max_internal_stops) { $readthrough = 1; }
			elsif ($internal_stop)
			{
				#  More stops than the feature may read through.  The old
				#  behaviour called this a broken match and cropped the gene
				#  at the HSP edge, which puts the C-terminus at the FIRST
				#  stop -- the readthrough site -- and so returns the short
				#  product under the long product's name.
				#
				#  The usual cause is not a broken match at all: the profile
				#  is longer than this genome's protein, so the alignment
				#  overruns the real terminator and the HSP ends up holding
				#  the readthrough stop AND the terminator.  Odontoglossum
				#  ringspot virus (12238.214) has its amber at residue 1112
				#  and its terminator at 1596 against a 1616-residue profile;
				#  it was called at 1112 aa and flagged "too short".
				#
				#  internal_stop : 1 means "read through one stop and end at
				#  the next", so do exactly that: keep $max_internal_stops
				#  stops and terminate at the one after them.
				my $seen = 0;
				for my $r (0 .. (length($hseq) - 1))
				{
					next unless substr($hseq, $r, 1) eq '*';
					$seen++;
					next if $seen <= $max_internal_stops;
					$terminate_at = $r;
					last;
				}
				#  Only the overrun case should take this path. A genome with
				#  frameshifting indels carries stops scattered from early on,
				#  and terminating at the second of those returns a fragment:
				#  Tobacco mild green mosaic virus 12241.68 gave a 23 aa
				#  "RNA-dependent RNA polymerase" and Bottle gourd mottle virus
				#  2034161.3 gave 167 aa. Require the result to reach the
				#  feature's declared min_len; below that the match really is
				#  broken and the old behaviour is the honest answer.
				if (defined $terminate_at && $feat_min_len
				    && $terminate_at < $feat_min_len)
				{
					print STDERR "\t$pssmdir read-through would terminate at residue ${\($terminate_at + 1)}, below min_len $feat_min_len; treating as broken\n";
					$terminate_at = undef;
				}
				if (defined $terminate_at)
				{
					$readthrough = 1;
					print STDERR "\t$pssmdir declares internal_stop and the match carries $n_stops stops (max $max_internal_stops); reading through $max_internal_stops and terminating at residue ${\($terminate_at + 1)}\n";
				}
				else
				{
					print STDERR "\t$pssmdir declares internal_stop but the match carries $n_stops stops (max $max_internal_stops); treating as broken\n";
				}
			}
		}

		my ($gene_begin, $gene_end);
		if (defined $terminate_at)
		{
			#  $hseq has its alignment gaps stripped, so residue $r of the hit
			#  occupies three contiguous contig bases counted from the match's
			#  5' end.  Include the stop codon, by the same convention
			#  scan_to_stop_codon uses.
			if ($strand eq "-")
			{
				$gene_end   = $to;
				$gene_begin = $to - (3 * $terminate_at) - 2;
			}
			else
			{
				$gene_begin = $from;
				$gene_end   = $from + (3 * $terminate_at) + 2;
			}
			print STDERR "\tTerminated at read-through limit\twas: $from to $to\tnow: $gene_begin to $gene_end\n";
		}
		elsif ((! $downstream_ext) || ($n_stops && ! $readthrough))
		{
			$gene_begin = $from;
			$gene_end = $to;
		}
		else
		{
			($gene_begin, $gene_end)= scan_to_stop_codon ($from, $to, $contigH{$contig});
			print STDERR "\tScanning to Stop codon, Original Coords: $from to $to\tNew Coords: $gene_begin to $gene_end\n"; 	

		}
		#print STDERR "COV = $best_results->[$i]->{cov}\n";

		
		## If a match contains an internal stop, everything after the stop is cropped by default.		
		my $new_end;
		if ($n_stops && (! $readthrough))
		{
			print STDERR "\tMatch contains $n_stops stop codon(s), cropping\n";
			$new_end = crop_to_stop_codon($gene_begin, $gene_end, $hseq);
		
			#check the coverage.
			# Coverage of the RETAINED (pre-stop) portion of the hit vs the query.
			# Prior versions divided \$len (whole-genome length) here, so this check
			# never fired.  Corrected below -- NOTE this can now drop low-coverage
			# features that previously slipped through (gist #4).
			#  Same denominator change as in matching_tblastn_hsps_json: the
			#  question is how much of the PROFILE survives cropping, so that
			#  one cov_cutoff value means one thing everywhere in this file.
			#  Falls back to the old denominator if query_len is unavailable.
			(my $hseq_pre_stop = $hseq) =~ s/\*.+//s;
			my $cov2_denom = $best_results->[$i]->{qlen}
			                 || (abs(($best_results->[$i]->{q_to} - $best_results->[$i]->{q_from})+1));
			my $cov2 = length($hseq_pre_stop) / $cov2_denom;

			if ($cov2 < $cov_cutoff)
			{
				print STDERR "\tCoverage prior to stop codon \($cov2\) is lower than cutoff: $cov_cutoff\n";
				next;
			}
			print STDERR "\tCropping to coordinates: $gene_begin\tto\t$new_end\n"; 			
		}	
		if ($new_end){$gene_end = $new_end};	
		

		# When the pssm match doesn't start with an M, it will search to the left until it finds the first one.
		# This must be turned off if there is a non-AUG start.

		my ($new_gene_begin, $new_gene_end); 
		if (($hseq !~ /^M/i) && ($upstream_ext))
		{
			($new_gene_begin, $new_gene_end) = scan_to_met_start( $gene_begin, $gene_end, $contigH{$contig});
			print STDERR "\tScanning for Met start, Original Coords: $gene_begin to $gene_end\tNew Coords: $new_gene_begin to $new_gene_end\n";

		}
		if ($new_gene_begin){$gene_begin = $new_gene_begin};	


		my $gene = &gjoseqlib::DNA_subseq($contigH{$contig}, $gene_begin, $gene_end );	
		my $protein = &gjoseqlib::translate_seq( $gene );

		#  require_met_start: drop a hit whose first codon is not ATG.
		#  For a feature whose whole identity IS an upstream initiation codon.
		#  A PSSM cannot veto on one column: an isoform that differs from its
		#  shorter sibling only by an N-terminal extension still matches at
		#  full coverage when that extension's start codon is mutated away, and
		#  the annotator then emits a protein that no ribosome can begin.
		#  Measured on Orthohepadnavirus HBwx: 6 of 29 genomes with an open but
		#  ATG-less pre-X frame were called, every one of them L-initiated.
		#  upstream_ext is not the answer -- it only fires when the hit does not
		#  already start with Met, and scan_to_met_start would walk further left
		#  to a different Met and emit something longer and equally wrong.
		#  Default off: absent from the JSON, nothing changes.
		if ($require_met && ($protein !~ /^M/i))
		{
			print STDERR "\tRejected: require_met_start is set and the first residue is not Met \($gene_begin to $gene_end\)\n";
			next;
		}

		if ($start_to_met){$protein =~ s/^[A-Z]/M/i;}   # M not m: /i affects the pattern, not the replacement (gist #5)

		#  transl_except: a declared single-residue translation exception.
		#  Default off -- absent from the JSON, nothing changes.
		if (my $te = $options->{$virus}->{features}->{$pssmdir}->{transl_except})
		{
			$protein = &apply_transl_except($protein, $te, $pssmdir);
		}

		# Set up calling non-pssm features that are anchored to pssm coordinates
		if (exists $options->{$virus}->{features}->{$pssmdir}->{non_pssm_partner})
		{
			my @non_pssms = @{$options->{$virus}->{features}->{$pssmdir}->{non_pssm_partner}};
			
			for my $i (0..$#non_pssms)
			{
				my $start_coord;
				my $stop_coord;
				my $feat = $non_pssms[$i];
				#if the current pssm match feature corresponds with the non-pssm start site
				if ($options->{$virus}->{features}->{$feat}->{begin}->{begin_pssm} eq $pssmdir) 
				{
					$non_pssm_feat->{$feat}->{START_OFFSET} = $options->{$virus}->{features}->{$feat}->{begin}->{begin_offset};
					if ($options->{$virus}->{features}->{$feat}->{begin}->{begin_pssm_loc} =~ /START/)
					{	
						push @{$non_pssm_feat->{$feat}->{COORD}->{$contig}->{START}}, $gene_begin;
					}
					elsif ($options->{$virus}->{features}->{$feat}->{begin}->{begin_pssm_loc} =~ /STOP/)
					{
						push @{$non_pssm_feat->{$feat}->{COORD}->{$contig}->{START}}, $gene_end;
					}
				}
				elsif ($options->{$virus}->{features}->{$feat}->{end}->{end_pssm} eq $pssmdir) 
				{
					$non_pssm_feat->{$feat}->{STOP_OFFSET} = $options->{$virus}->{features}->{$feat}->{end}->{end_offset};
					if ($options->{$virus}->{features}->{$feat}->{end}->{end_pssm_loc} =~ /START/)
					{
						push @{$non_pssm_feat->{$feat}->{COORD}->{$contig}->{STOP}}, $gene_begin;
					}
					elsif ($options->{$virus}->{features}->{$feat}->{end}->{end_pssm_loc} =~ /STOP/)
					{
						push @{$non_pssm_feat->{$feat}->{COORD}->{$contig}->{STOP}}, $gene_end;
					}
				}			
				$non_pssm_feat->{$feat}->{ANNO}     = $options->{$virus}->{features}->{$feat}->{anno};
				$non_pssm_feat->{$feat}->{MIN}      = $options->{$virus}->{features}->{$feat}->{min_len};
				$non_pssm_feat->{$feat}->{MAX}      = $options->{$virus}->{features}->{$feat}->{max_len};			
				$non_pssm_feat->{$feat}->{AA}       = $options->{$virus}->{features}->{$feat}->{translate};
				$non_pssm_feat->{$feat}->{TYPE}     = $options->{$virus}->{features}->{$feat}->{feature_type};
				$non_pssm_feat->{$feat}->{SYMBOL}   = $options->{$virus}->{features}->{$feat}->{gene_symbol};
			}
		}
			#  element 10 is the HSP bit score: the collision step before output
			#  keeps the best-scoring profile at any one set of coordinates.
			push @all_seqs, ([$best_results->[$i]->{contig}, $gene_begin, $gene_end, $anno, $strand, $best_pssm, $gene, $protein, $feature_type, $symbol, $best_results->[$i]->{bit}]); 
	}
	print STDERR "-----------------------\n"; 
}


#add any non-pssm features that are anchored to PSSM coordinates
if ($non_pssm_feat)
{
	my @tuples = call_non_pssm_features($non_pssm_feat, \%contigH);   # pass a ref, not a flattened hash (gist #13)
	push @all_seqs, @tuples;
}


#Tuple is:	
# 0 contig
# 1 start
# 2 end
# 3 anno
# 4 strand
# 5 pssm  (this is the full pssmfile name)
# 6 gene
# 7 protein
# 8 feature_type	
# 9 symbol

# $virus is the best virus match
# Sort the output in order of contig and then start position. 

my (@prot_seqs, @gene_seqs);
my $count = 0;
foreach (@contig_order)
{
	my $contig = $_;
	my @features = ();
	for my $i (0..$#all_seqs)
	{
		if ($all_seqs[$i][0] eq $contig)
		{
			push @features, $all_seqs[$i];		
		}		
	}
	my @sorted =  sort { $a->[1] <=> $b->[1] } @features;
	#  ONE CALL PER PROFILE PER ORF.  Every HSP that clears the cutoffs becomes
	#  a call, and extension to the Met and the stop then maps several HSPs of
	#  one profile -- a repeat-rich protein, or a match broken by an indel -- onto
	#  the SAME coordinates.  Nothing removed the copies.  Measured on the
	#  Orthoherpesviridae audit, 9 Dec 2026: 6,700 identical duplicates across
	#  13 of 16 modules (Roseolovirus UNC2 1,520; Simplexvirus UNC46 659;
	#  Varicellovirus UL3_5 237), none flagged, because the features that
	#  repeat most carry no copy_num.  Identical contig, start, end, strand and
	#  profile is the same call; anything else is kept.
	#  ONE CALL PER LOCUS.  Paralogue profiles each clear their own cutoff on
	#  the same ORF and emit calls under different names.  Poxviridae, 14 Dec
	#  2026: 55% of Avipoxvirus and 60% of Entomopoxvirinae calls were such
	#  copies, up to 117 names on one ORF.  No cutoff separates them in a
	#  multi-species module (a profile's distant orthologue can score below its
	#  paralogue in a close species), but within ONE genome the locus's own
	#  profile out-scores the others.  Two rules, applied to scored calls only
	#  (unscored anchored features are never dropped), keyed by feature type:
	#
	#   1. EXACT  -- same contig, start, end, strand: the best bit score names
	#      the locus (tie: profile name, for a deterministic result).
	#   2. SAME STOP, DIFFERENT START -- one ORF, several profiles placing its
	#      start at different Mets.  The best-scoring call stands; among calls
	#      within 10% of that score the longest start stands.  The rest are
	#      dropped.  A feature declared
	#      "alt_start": 1 in the JSON is a documented alternative-initiation
	#      product (E3L 19 kDa form, ORFV020 sh20) and is never dropped.
	#
	#  A real duplicate or a gene broken into two HSPs sits at a different stop
	#  and is untouched.  Every call in every collision is written to
	#  <prefix>.paralogs.log with its coordinates, profile and bit score.
	my %drop;          # tuple ref -> 1
	my @plog;          # paralogs.log rows
	my %is_alt;
	foreach my $f (keys %{$options->{$virus}->{features}})
	{
		$is_alt{$options->{$virus}->{features}->{$f}->{anno}} = 1
			if $options->{$virus}->{features}->{$f}->{alt_start};
	}
	my $pkey = sub { my $p = $_[0]; $p =~ s/^.*?\.//; $p =~ s/\.\d+\.pssm$//; $p };
	#  rule 1
	my %exact;
	foreach (@sorted)
	{
		next unless defined $_->[10];
		push @{$exact{join("\t", @{$_}[0, 1, 2, 4, 8])}}, $_;
	}
	foreach my $k (keys %exact)
	{
		my @c = sort { $b->[10] <=> $a->[10] || $a->[5] cmp $b->[5] } @{$exact{$k}};
		next if @c < 2;
		for my $i (0 .. $#c)
		{
			$drop{$c[$i]} = 1 if $i;
			push @plog, [$c[$i], 'exact', ($i ? 'DROPPED' : 'KEPT'), $c[0]];
		}
	}
	#  rule 2 -- over the calls rule 1 kept.  OPT-IN per module
	#  ("same_stop_rule": 1 in the module block): most families carry real
	#  3'-coterminal products that share a stop with a longer gene (polyoma
	#  VP3, parvo VP2/VP3, AAV Rep52/40, HBV S/M/L, herpes UL26.5/UL80.5,
	#  influenza PA-N155) and would lose them.  A module opts in only after
	#  its documented short forms carry "alt_start": 1.
	my %stop;
	foreach (@sorted)
	{
		last unless $options->{$virus}->{same_stop_rule};
		next unless defined $_->[10] && !$drop{$_};
		push @{$stop{join("\t", @{$_}[0, 2, 4, 8])}}, $_;
	}
	foreach my $k (keys %stop)
	{
		my @c = @{$stop{$k}};
		next if @c < 2;
		#  score decides first: a paralogue profile that reaches an upstream
		#  Met scores far below the true gene and must not take its locus.
		#  Only among calls within 10% of the top score does the longer
		#  start win (the same gene called from two Mets).
		my ($top) = sort { $b <=> $a } map { $_->[10] } @c;
		my @long = sort { ($b->[10] >= 0.9 * $top) <=> ($a->[10] >= 0.9 * $top)
		               || abs($b->[2] - $b->[1]) <=> abs($a->[2] - $a->[1])
		               || $b->[10] <=> $a->[10] || $a->[5] cmp $b->[5] } @c;
		my $w = $long[0];
		foreach my $t (@long)
		{
			my $st = ($t == $w) ? 'KEPT'
			       : $is_alt{$t->[3]} ? 'PROTECTED_ALT_START'
			       : 'DROPPED';
			$drop{$t} = 1 if $st eq 'DROPPED';
			push @plog, [$t, 'same_stop', $st, $w];
		}
	}
	if (@plog)
	{
		if (open(my $PL, ">>", "$base/$prefix.paralogs.log"))
		{
			print $PL join("\t", qw(genome contig start end strand feature_type rule status
				pssm feature anno bit aa_len winner_pssm winner_bit)), "\n"
				unless -s "$base/$prefix.paralogs.log";
			foreach my $r (sort { $a->[0][0] cmp $b->[0][0] || $a->[0][2] <=> $b->[0][2]
			                      || $a->[1] cmp $b->[1] || $b->[0][10] <=> $a->[0][10] } @plog)
			{
				my ($t, $rule, $st, $w) = @$r;
				printf $PL "%s\t%s\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.1f\t%d\t%s\t%.1f\n",
					$prefix, $t->[0], $t->[1], $t->[2], $t->[4], $t->[8], $rule, $st,
					$t->[5], $pkey->($t->[5]), $t->[3], $t->[10], length($t->[7] // '') - (($t->[7] // '') =~ /\*$/ ? 1 : 0),
					$w->[5], $w->[10];
			}
			close $PL;
		}
	}
	my %emitted;
	foreach(@sorted)
	{
		my $dupkey = join("\t", @{$_}[0, 1, 2, 4, 5]);
		if ($emitted{$dupkey}++)
		{
			print STDERR "\tduplicate call dropped: $_->[9] $_->[0] $_->[1]..$_->[2] $_->[4] ($_->[5])\n";
			next;
		}
		if ($drop{$_})
		{
			printf STDERR "\tcollision dropped: %s score %.1f at %s %d..%d %s (see %s.paralogs.log)\n",
				$_->[5], $_->[10], $_->[0], $_->[1], $_->[2], $_->[4], $prefix;
			next;
		}
		#  On a doubled contig every real feature appears twice, so a profile
		#  can also pair the 5' end of one copy with the 3' end of the NEXT --
		#  the same feature, read as though it spanned a whole genome length.
		#  A real feature on a circle of length L cannot be longer than L, so
		#  one comparison removes that entire class of artifact. It is cheaper
		#  and more certain than trying to spot the pairing itself.
		if ($circular_len{$contig})
		{
			my $span = abs($_->[2] - $_->[1]) + 1;
			if ($span > $circular_len{$contig})
			{
				print STDERR "\tWARNING: $_->[9] spans $span nt on a circle of ",
					"$circular_len{$contig} nt -- impossible; dropped as a ",
					"duplicate-copy artifact of the doubled contig\n";
				next;
			}
		}

		$count ++;
		# this is just a silly place holder unitl bob can help me get set up with official
		# ID generation
		my $prot_id = "lv\|$tax\.$version\.$_->[8]\.$count"; 
		
		#Trimming the star from the end of the protein sequence. 
		#This could be removed if its unwanted.
		my $protein = $_->[7];
		$protein =~ s/\*$//g;

		#  Never emit a feature with no sequence. An empty gene or protein
		#  string makes a malformed triple, and print_alignment_as_fasta
		#  below dies with "Bad sequence entry" -- taking the whole genome
		#  down, so a single bad feature produced no output at all rather
		#  than one missing feature.
		unless (defined $_->[6] && length $_->[6] && defined $protein && length $protein)
		{
			print STDERR "\tWARNING: $prot_id ($_->[9]) has an empty ",
				(defined $_->[6] && length $_->[6] ? "protein" : "gene"),
				" sequence; feature dropped\n";
			next;
		}
		push @gene_seqs, ([$prot_id, $_->[3], $_->[6]]);
		push @prot_seqs, ([$prot_id, $_->[3], $protein]);
		
		# Original Feature Table looks like this:
		# genome_id	genome_name	accession	annotation_source	feature_type	patric_id	refseq_locus_tag	start	end	strand	na_length	gene	product	plfam_id	pgfam_id
		# For now, I will keep:
		# genome_id	genome_name	accession(contig)	annotation_source	feature_type	madeupid	Gene_symbol	start	end	strand	na_length	Fam	Closest_Genome	best_contig_bit pssm	product	NT_Seq	AA_seq


		my $na_len = length $_->[6];
		unless($no_out)
		{
			if ($append_seqs)
			{
				print TBL "$tax\.$version\t$genome_name\t$_->[0]\tLV\t$_->[8]\t$prot_id\t$_->[9]\t$_->[1]\t$_->[2]\t$_->[4]\t$na_len\t$virus\t$best_rep\t$best_contig_bit\t$best_rep_ids\t$best_rep_name\t$_->[5]\t$_->[3]\t$_->[6]\t$_->[7]\n";
			}
			else
			{
				print TBL "$tax\.$version\t$genome_name\t$_->[0]\tLV\t$_->[8]\t$prot_id\t$_->[9]\t$_->[1]\t$_->[2]\t$_->[4]\t$na_len\t$virus\t$best_rep\t$best_contig_bit\t$best_rep_ids\t$best_rep_name\t$_->[5]\t$_->[3]\n";
			}
		}
		if($tbl_only)
		{
			if ($append_seqs)
			{
				print "$tax\.$version\t$genome_name\t$_->[0]\tLV\t$_->[8]\t$prot_id\t$_->[9]\t$_->[1]\t$_->[2]\t$_->[4]\t$na_len\t$virus\t$best_rep\t$best_contig_bit\t$best_rep_ids\t$best_rep_name\t$_->[5]\t$_->[3]\t$_->[6]\t$_->[7]\n";
			}
			else
			{
				print "$tax\.$version\t$genome_name\t$_->[0]\tLV\t$_->[8]\t$prot_id\t$_->[9]\t$_->[1]\t$_->[2]\t$_->[4]\t$na_len\t$virus\t$best_rep\t$best_contig_bit\t$best_rep_ids\t$best_rep_name\t$_->[5]\t$_->[3]\n";
			}		
		}
		if($ctbl)
		{
			if ($append_seqs)
			{
				print CTBL "$tax\.$version\t$genome_name\t$_->[0]\tLV\t$_->[8]\t$prot_id\t$_->[9]\t$_->[1]\t$_->[2]\t$_->[4]\t$na_len\t$virus\t$best_rep\t$best_contig_bit\t$best_rep_ids\t$best_rep_name\t$_->[5]\t$_->[3]\t$_->[6]\t$_->[7]\n";

			}
			else
			{
				print CTBL "$tax\.$version\t$genome_name\t$_->[0]\tLV\t$_->[8]\t$prot_id\t$_->[9]\t$_->[1]\t$_->[2]\t$_->[4]\t$na_len\t$virus\t$best_rep\t$best_contig_bit\t$best_rep_ids\t$best_rep_name\t$_->[5]\t$_->[3]\n";

			}
		}
	}
}




#  A genome can route to a module and still match no profile. That is a
#  legitimate result -- an empty annotation -- but write_fasta() requires its
#  first argument to be an array ref and confesses "Bad sequence entry passed
#  to print_alignment_as_fasta" when handed an empty list. The run then died
#  and produced NOTHING, so "no features found" was indistinguishable from a
#  crash. One genome in 1356 (11292.18743) hit this.
#  Per JJD: a genome that matched a rep contig but called no features is still
#  worth recording. The BLASTn hit says which taxon was selected and how
#  strongly, and that belongs in the GTO even with an empty feature set.
#
#  It has to be emitted here, because annotate_by_viral_pssm-GTO.pl reads the
#  close-genome fields (columns 12-16) off the FEATURE ROWS of this script's
#  stdout. No rows meant $close_id, $close_name, $close_bit and $viral_family
#  all stayed undef, and the GTO came back with an empty close_genomes entry
#  and no viral_family -- the taxon assignment silently lost.
#
#  The row carries feature type "no_features_called", which the GTO parser
#  picks up for close_genomes and viral_family but does NOT turn into a
#  feature: it only builds one for /(mat_peptide)|(CDS)/.
#  Tell the next stage which contigs were doubled, and what their true length
#  was. annotate_by_viral_pssm-GTO.pl builds its GTO from the ORIGINAL input
#  file, so without this the GTO would carry a contig of length L while the
#  features on it carry coordinates running up to 2L -- sequence and
#  coordinates disagreeing the moment they enter the pipe, and the splice
#  stage hunting for an exon in a contig that stops short of it.
#
#  Carried as a sentinel ROW rather than a new column, because the flat table
#  has fixed columns that other consumers parse positionally, and because the
#  "no_features_called" row below already establishes the pattern. Columns
#  12-16 repeat the close-genome fields: the GTO parser assigns those from
#  every row it reads, so a row that left them blank would wipe the taxon
#  assignment. Type "circular_contig" matches neither /(mat_peptide)|(CDS)/
#  nor /RNA/, so it never becomes a feature.
for my $c (sort keys %circular_len)
{
	my $crow = join("\t", "$tax.$version", $genome_name, $c, "LV",
		"circular_contig", "", "", "", "", "", $circular_len{$c},
		$virus, $best_rep, $best_contig_bit, $best_rep_ids, $best_rep_name,
		"", "Circular replicon; contig doubled for annotation") . "\n";
	print $crow if $tbl_only;
	print TBL $crow unless $no_out;
	print CTBL $crow if $ctbl;
}

unless (@gene_seqs)
{
	my $blank = join("\t", "$tax.$version", $genome_name, "", "LV",
		"no_features_called", "", "", "", "", "", 0,
		$virus, $best_rep, $best_contig_bit, $best_rep_ids, $best_rep_name,
		"", "Routed to $virus; no profile above threshold") . "\n";
	print $blank if $tbl_only;
	print TBL $blank unless $no_out;
	print STDERR "\tNo features called; recorded the $virus match ",
		"($best_rep, $best_contig_bit bits) so the taxon is not lost\n";
}

unless($no_out)
{
	&gjoseqlib::print_alignment_as_fasta(\*DNA, @gene_seqs) if @gene_seqs;
	&gjoseqlib::print_alignment_as_fasta(\*AA, @prot_seqs) if @prot_seqs;
}
if ($dna_only)
{
	&gjoseqlib::print_alignment_as_fasta(\@gene_seqs) if @gene_seqs;
}
if ($aa_only)
{
	&gjoseqlib::print_alignment_as_fasta(\@prot_seqs) if @prot_seqs;
}


chdir ($base);
unless ($keep_temp){system "rm -rf $tmp";}



##############sub call_non_pssm_features####################
#   Calles non pssm-based features that can be called based on 
#   protein coordinates.
#
#   call_non_pssm_features ($non_pssm_feat, $contigH)
#
#-----------------------------------------------------------
sub call_non_pssm_features
{
	my ($featH, $contigH) = @_;
	my @seq_data;
		
	foreach (keys %$featH)
	{
		my $feat          = $_;
		my $anno          = $featH->{$feat}->{ANNO};
		my $min           = $featH->{$feat}->{MIN};
		my $max           = $featH->{$feat}->{MAX};
		my $aa            = $featH->{$feat}->{AA};
		my $start_offset  = $featH->{$feat}->{START_OFFSET};
		my $stop_offset   = $featH->{$feat}->{STOP_OFFSET};
		my $feature_type  = $featH->{$feat}->{TYPE};
		my $symbol        = $featH->{$feat}->{SYMBOL};


		foreach (keys %{$featH->{$feat}->{COORD}})
		{
			my $contig = $_;
			
			if (($featH->{$feat}->{COORD}->{$contig}->{START}) && ($featH->{$feat}->{COORD}->{$contig}->{STOP}))
			{	
				my @starts = @{$featH->{$feat}->{COORD}->{$contig}->{START}};
				my @stops  = @{$featH->{$feat}->{COORD}->{$contig}->{STOP}};			
			
				for my $i (0..$#starts)
				{			
					my $start = $starts[$i]; 
					for my $j (0..$#stops)
					{
						my $stop = $stops[$j];
						if ($stop)
						{
							my ($strand, $begin, $end);
							if ($start < $stop)
							{
								$strand = "+";
								$begin = $start + $start_offset;   # was += : mutated $start across STOP anchors (gist #7)
								$end   = $stop  - $stop_offset;													
							}
							elsif ($start > $stop)
							{
								$strand = "-";
								$begin = $start - $start_offset;
								$end   = $stop  + $stop_offset;						
							}
					
					
							if ((abs($begin - $end) <= $max) && (abs($begin - $end) >= $min))
							{
								print STDERR "\tCalling non-PSSM feature\t$anno\tbegin: $begin\tend: $end\n"; 
								my $nt = &gjoseqlib::DNA_subseq($contigH->{$contig}, $begin, $end); 
								my $prot;
								if ($aa){ $prot = &gjoseqlib::translate_seq( $nt );}
								if ($prot =~ /\*(?!$)/)# It will not record a position-called protein with stops
								{
									print STDERR "\tInternal stop(s) found in non-pssm feature. No assignment made for $anno\n";
								}
								else
								{
									push @seq_data, ([$contig, $begin, $end, $anno, $strand, $feat, $nt, $prot, $feature_type, $symbol]);
								}
							}
						}
					}
				}
			}
		}
	}
	return @seq_data;
}













##########################sub crop_to_stop_codon###########
#
# Returns new gene boundaries, ignoring everything after the stop codon.
# Returns gene boundaries with stop codon by convention
#
#  $gene_end = crop_to_stop_codon($gene_start, $gene_end ,$hseq)
#  hseq is the AA sequence blast match containing the stop character (*)
#
#----------------------------------------------------------
sub crop_to_stop_codon
{
	my ($from, $to, $hseq) = @_; 		
	my $gene_end;
	$hseq =~ s/\*.+//g;
	my $len = length ($hseq); 
	my $to_keep = ($len * 3); 
	if ($from < $to){$gene_end = ($from + (($to_keep + 3) - 1))}
	if ($from > $to){$gene_end = (($from - ($to_keep) - 3) + 1) }
	return $gene_end;
}
###########################################################



##########################sub scan_to_stop_codon###########
# Looks beyond the end of the called blast boundaries to find the next stop codon
# returns the new gene coordinates, which includes the stop codon by convention
# The contig is the DNA string.  It is needed to ensure that you don't fall off of either end.
#
#   ($gene_begin, $gene_end)= scan_to_stop_codon ($to, $from, $contig);
#
#----------------------------------------------------------

sub scan_to_stop_codon
{
	my ($from, $to, $contig) = @_;
	my $len = length $contig; 
	my $end = $to;
		
	if ($from < $to)
	{		
		for (my $i = $end; $i <= ($len - 3); $i += 3) # This is zero indexed
		{
			my $codon = &gjoseqlib::DNA_subseq($contig, ($i +1), ($i + 3) ); #<--- these are equivalent.
			my $aa = &gjoseqlib::translate_codon( $codon ); 
			
			if ($aa =~ /\*/) 
			{
				$end = ($i + 3);  #move the end position to the end of the stop codon and quit.
				print STDERR "\tC-term Extended\twas: $to\tnow: $end\t$codon\t$aa\n";
				last;	
			}		
			elsif ($aa =~ /x/i) 
			{
				print STDERR "\tC-term Extension X found was: $to\tnow: $end\t$codon\t$aa\n";
				last;	
			}		
			else
			{
				$end = ($i + 3);
				print STDERR "\tC-term Extended\twas: $to\tnow: $end\t$codon\t$aa\n";
			}		
		}
	}

	## Reverse:

	elsif ($from > $to)
	{		
		for (my $i = $end; $i > 3; $i -= 3) # This is zero indexed
		{
			my $codon = &gjoseqlib::DNA_subseq($contig, ($i -1), $i - 3); #<--- these are equivalent.
			my $aa = &gjoseqlib::translate_codon( $codon ); 

			if ($aa =~ /\*/) 
			{
				$end = ($i - 3);  #move the end position to the end of the stop codon and quit.
				print STDERR "\tC-term Extended\twas: $to\tnow: $end\t$aa\t$codon\n";

				last;	
			}		
			elsif ($aa =~ /x/i) 
			{
				print STDERR "\tC-term Extension X found was: $to\tnow: $end\t$codon\t$aa\n";
				last;	
			}		
			else
			{
				$end = ($i - 3);
				print STDERR "\tC-term Extended\twas: $to\tnow: $end\t$codon\t$aa\n";
			}		
		}
	}	
	return ($from, $end);
}
###########################################################


##########################sub scan_to_met_start#############
#
# Looks upstream for a new Met start codon.
# Returns the start position for the new Met codon.
# Does not consider alternative start codons.
#  ($new_gene_begin, $new_gene_end) = scan_to_met_start($gene_start, $gene_end, $contig)
# 
#-----------------------------------------------------------
sub scan_to_met_start
{
	my ($from, $to, $contig) = @_;
	my $len = length $contig; 
	my $start = $from;

	if ($from < $to)
	{		
		for (my $i = ($start - 3); $i >= 0; $i -= 3) # This is zero indexed
		{
			my $codon = &gjoseqlib::DNA_subseq($contig, $i, ($i + 2)); 
			my $aa = &gjoseqlib::translate_codon( $codon ); 

			if ($aa =~ /m/i) 
			{
				$start = $i;  #move the end position to the end of the stop codon and quit.
				print STDERR "\tN-term Extension Met found: was: $from\tnow: $start\t$aa\t$codon\n";
				last;	
			}		
			elsif ($aa =~ /x|\*/i) 
			{
				print STDERR "\tN-term Extension stopping was: $from\tnow: $start\t$codon\t$aa\n";
				last;	
			}		
			else
			{
				$start = $i;
				print STDERR "\tN-term Extended\twas: $from\tnow: $start\t$codon\t$aa\n";
			}		
		}
	}
	
	### Reverse:
	if ($from > $to)
	{		
		
		for (my $i = ($start + 1); $i <= ($len - 2); $i += 3) # This is zero indexed
		{
			my $codon = &gjoseqlib::DNA_subseq($contig, ($i + 2), $i); 
			my $aa = &gjoseqlib::translate_codon( $codon ); 

			if ($aa =~ /m/i) 
			{
				$start = ($i + 2);  #move the end position to the end of the stop codon and quit.
				print STDERR "\tN-term Extension Met found: was: $from\tnow: $start\t$aa\t$codon\n";
				last;	
			}		
			elsif ($aa =~ /x|\*/i) 
			{
				print STDERR "\tN-term Extension stopping was: $from\tnow: $start\t$codon\t$aa\n";
				last;	
			}		
			else
			{
				$start = ($i + 2);
				print STDERR "\tN-term Extended\twas: $from\tnow: $start\t$codon\t$aa\n";
			}		
		}
	}	
	return ($start, $to);
}
###########################################################


##########################sub apply_transl_except#####
#
#  A declared single-residue translation exception.
#
#  Some viruses make a second protein from one ORF by changing what a single
#  codon means, rather than by splicing or shifting frame.  The delta antigen
#  is the worked case.  ADAR1 edits the amber codon that terminates the small
#  antigen (UAG) to UGG, and translation continues for 19 more codons into the
#  large antigen -- a different protein, with a farnesylation box the small one
#  lacks, required for virion assembly rather than for replication.  A genome
#  in the database may carry the unedited codon (TAG, translating as *), the
#  edited codon (TGG -> W), or an ambiguity code where the deposit came from a
#  mixed population (TRG -> X).  All three are the same situation, and the long
#  form's residue is W in every one of them.
#
#  The feature declares:
#
#     "transl_except" : { "replace_residue" : ["X","*"],
#                         "insert_residue"  : "W",
#                         "offset"          : [19,20],
#                         "from"            : "C-term" }
#
#  which reads: within 19 to 20 residues of the protein's C-terminus, a residue
#  that translated as X or * is really W.  Nothing in that is specific to RNA
#  editing; any declared single-residue exception uses the same four keys, and
#  "from" : "N-term" anchors one near the start instead.
#
#  The offsets are measured on the emitted protein, never on the profile, so no
#  part of this depends on which PSSM won the hit or on how the collection
#  happened to cluster.  That is deliberate: a column recorded against a PSSM
#  query is valid only for the build that produced it, and silently wrong after
#  the next reclustering.  Offsets count the last residue as 1 (or the first as
#  1 when anchored at the N-terminus), and a terminator is not counted, so the
#  numbers mean what they mean in a deposited sequence.
#
#  This is independent of internal_stop and must stay that way.  Only a genome
#  carrying the unedited stop needs the readthrough; one carrying TRG has no
#  stop at all and reaches its terminator by the ordinary path.  Of 1,043 HDV
#  genomes with a callable antigen, 508 hold TAG and 535 hold TRG or TGG, so
#  folding the substitution into the readthrough branch would quietly leave an
#  X in the product of half the dump, at correct coordinates, with nothing
#  reporting a problem.
#
#  Exactly one residue in the window must qualify.  Across all 1,078 large
#  delta antigen deposits in BV-BRC, offsets 19-20 hold one X or * in 560 of
#  them, none in 518 (those already read W), and more than one in none.  When
#  more than one does qualify -- an N-masked genome, say -- substituting would
#  mean guessing which column was the exception, so nothing is substituted and
#  the reason is logged.  The feature is still called; it carries the residue
#  the genome actually encodes, which is the honest answer.
#
sub apply_transl_except
{
	my ($protein, $te, $pssmdir) = @_;
	return $protein unless ref $te eq 'HASH' && defined $protein && length $protein;

	my $insert = $te->{insert_residue};
	unless (defined $insert && length($insert) == 1)
	{
		print STDERR "\t$pssmdir declares transl_except with no single-residue insert_residue; ignored\n";
		return $protein;
	}

	my @replace = ref $te->{replace_residue} eq 'ARRAY' ? @{$te->{replace_residue}}
	            : defined $te->{replace_residue}        ? ($te->{replace_residue})
	            :                                         ();
	unless (@replace)
	{
		print STDERR "\t$pssmdir declares transl_except with no replace_residue; ignored\n";
		return $protein;
	}
	my %replace = map { $_ => 1 } @replace;

	my ($lo, $hi);
	if (ref $te->{offset} eq 'ARRAY') { ($lo, $hi) = @{$te->{offset}}[0,1]; $hi //= $lo; }
	else                              { $lo = $hi = $te->{offset}; }
	unless (defined $lo && defined $hi && $lo >= 1 && $hi >= $lo)
	{
		print STDERR "\t$pssmdir declares transl_except with an unusable offset; ignored\n";
		return $protein;
	}

	my $from = lc($te->{from} // 'n-term');
	unless ($from eq 'c-term' || $from eq 'n-term')
	{
		print STDERR "\t$pssmdir declares transl_except from '$from'; must be C-term or N-term; ignored\n";
		return $protein;
	}

	#  A terminator is not part of the protein and must not shift the offsets.
	#  It goes back untouched.  The emitted protein is stripped of it later, but
	#  this sub runs before that and cannot assume either state.
	my $term = ($protein =~ s/\*$//) ? '*' : '';
	my $len  = length $protein;

	my @hits;
	for my $k ($lo .. $hi)
	{
		my $i = ($from eq 'c-term') ? $len - $k : $k - 1;
		next if $i < 0 || $i >= $len;
		push @hits, $i if $replace{ substr($protein, $i, 1) };
	}

	#  Nothing to do: the genome already encodes the exception residue, or the
	#  window falls outside a truncated call.  Both are ordinary, not errors.
	return $protein . $term unless @hits;

	if (@hits > 1)
	{
		print STDERR "\t$pssmdir declares transl_except but ", scalar(@hits),
			" residues within offsets $lo-$hi of the $from qualify (",
			join(", ", map { ($_ + 1) . substr($protein, $_, 1) } @hits),
			"); cannot tell which is the exception, so none was substituted\n";
		return $protein . $term;
	}

	my $i   = $hits[0];
	my $was = substr($protein, $i, 1);
	substr($protein, $i, 1) = $insert;
	print STDERR "\t$pssmdir transl_except: residue ", $i + 1, " of $len ",
		"translated as $was; emitted as $insert\n";

	return $protein . $term;
}
###########################################################


##########################sub matching_tblastn_hsps_json#####
# Find the best hsp from a tblastn blast result in json format
  
# Start with this:
#	use JSON::XS;
#   open (IN, "tblastn -outfmt 13 -db $s_file -in_pssm $pssm_file |");
#	my $blast = decode_json(scalar read_file(\*IN));	
#
#
#  (@results, $best_bit) = matching_tblastn_hsps_json($blast, $bitscore_cutoff, $coverage_cutoff);
#
#	where @results is a hash reference of every hsp meeting the bit score and coverage cutoff
#
#----------------------------------------------------------
sub matching_tblastn_hsps_json
{
	my ($blast, $bit_cutoff, $cov_cutoff, $stops_ok) = @_;
	my $results = {};
	my @data;
	my $best_bit = 0;
	my $clean_bit = 0;    # best qualifying bit among HSPs with no stop (see below)
	
	my @output = @{$blast->{BlastOutput2}};   # deref: was a 1-elem list (gist #12)
	for my $i (0..$#output)
	{
		my $iterations = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations};	
		my $nitr = scalar @$iterations;

		for my $j (0..($nitr -1 ))
		{
			if ($blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{iter_num} == 1)   # == not = (gist #11)
			{
				my $hits = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{hits};
				my $nhits = scalar @$hits;
			
				for my $k (0..($nhits -1))
				{
					# okay for reference, if there are two contigs, the hsps will be split into two different "hits"
				
					# get the contig ID.  If i understand this correctly, the title has to be the same per HSP, so the hardcoded zero should be ok.
					my $contig = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{hits}->[$k]->{description}->[0]->{title};
					$contig =~ s/\s.+//g;								

					my $hsps = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{hits}->[$k]->{hsps};
					my $nhsps = scalar @$hsps;
															
					for my $l (0..($nhsps -1))
					{
						$results->{contig}    = $contig;
						$results->{bit}       = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{hits}->[$k]->{hsps}->[$l]->{bit_score};						
						$results->{hseq}      = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{hits}->[$k]->{hsps}->[$l]->{hseq};
						$results->{hit_from}  = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{hits}->[$k]->{hsps}->[$l]->{hit_from};
						$results->{hit_to}    = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{hits}->[$k]->{hsps}->[$l]->{hit_to};
						$results->{frame}     = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{hits}->[$k]->{hsps}->[$l]->{hit_frame};
						$results->{q_from}    = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{hits}->[$k]->{hsps}->[$l]->{query_from};
						$results->{q_to}      = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{hits}->[$k]->{hsps}->[$l]->{query_to};
						$results->{ali_len}   = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{hits}->[$k]->{hsps}->[$l]->{align_len};   # was {query_to} (copy-paste); field is currently unused
						$results->{e_val}     = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{hits}->[$k]->{hsps}->[$l]->{evalue};
						$results->{hsp_num}   = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{hits}->[$k]->{hsps}->[$l]->{num};
				
						#  COVERAGE IS A FRACTION OF THE PROFILE, NOT OF THE ALIGNMENT.
						#
						#  This read:
						#      length($hseq) / (q_to - q_from + 1)
						#  $hseq is the aligned HIT STRING INCLUDING GAP CHARACTERS,
						#  so its length is the alignment column count, while the
						#  denominator is the number of query residues aligned.
						#  Columns = query residues + gaps opened in the query, so
						#  the ratio is >= 1.0 by construction -- exactly 1.0 with
						#  no gaps and higher with them. It can never fall below a
						#  cutoff, so `$cov > $cov_cutoff` was always true and the
						#  coverage gate rejected nothing, in any module, ever.
						#
						#  Measured on 26 Oct 2026 over 7,556 HSPs from five HIV2
						#  features: minimum 1.0000, maximum 1.2963, zero below the
						#  declared 0.65 cutoff.
						#
						#  What the field is for is partial matches, and the case
						#  that exposed it is real: nef overlaps ~70-80% of U3 of
						#  the 3' LTR, and a provirus carries two identical LTRs, so
						#  a full-length proviral contig holds nef's C-terminal half
						#  a second time at its 5' end. The profile matches that copy
						#  honestly at up to 296 bits -- it IS nef sequence -- and it
						#  covers about half the profile. Dividing by query_len says
						#  so: those copies score 0.42-0.56 against a median of 1.00
						#  for a real nef.
						my $qlen = $blast->{BlastOutput2}->[$i]->{report}->{results}->{iterations}->[$j]->{search}->{query_len};
						$results->{qlen} = $qlen;
						my $cov = $qlen ? (($results->{q_to} - $results->{q_from} + 1) / $qlen) : 1;
						$results->{cov} = $cov;

						if (($results->{bit} > $bit_cutoff) && ($cov > $cov_cutoff))
						{	
							push @data, $results;

							#  SELECT THE PROFILE ON THE SAME HSPs WE RETURN.
							#
							#  $best_bit is what the caller ranks profiles by, and
							#  it used to be set in a second block that tested only
							#  the bit score -- so an HSP could raise $best_bit and
							#  then be filtered out of @data by coverage. The profile
							#  advertised a bit it could not deliver, won the
							#  comparison in the caller, and handed back a result set
							#  that no longer held that HSP. A rival profile with a
							#  genuinely covering HSP at a lower bit lost and was
							#  never consulted, so the feature went uncalled.
							#
							#  This was latent until 26 Oct 2026: coverage was
							#  computed against the alignment and so never rejected
							#  anything, which kept @data and $best_bit in agreement
							#  by accident. Fixing coverage let them disagree.
							#
							#  Seen on HIV2 NEF: 11709.3693 (winner 262.3 bits at
							#  cov 0.62, while NEF.13 covered 0.651 at 235.3) and
							#  11723.23442 (winner 209.5 at cov 0.47, while NEF.17
							#  covered 0.676 at 177.5). Both lost nef entirely.
							if ($results->{bit} > $best_bit)
							{
								$best_bit = $results->{bit};
							}
							#  The same disagreement, through stop codons. An HSP
							#  that aligns through a stop is cropped at its first
							#  stop downstream (unless the feature declares
							#  internal_stop or -ks is on), and the call is DROPPED
							#  when the pre-stop part covers less of the profile
							#  than cov_cutoff. Such an HSP advertises a bit it
							#  cannot deliver. Track the best DELIVERABLE bit --
							#  no stop, or a pre-stop part that survives that same
							#  test -- and the caller ranks profiles on it first.
							#
							#  Seen 12 Nov 2026, Adenoviridae: E4ORF1.10 won on
							#  3141913.4 at 56.5 bits with an HSP starting 23 codons
							#  upstream of the Met, through a stop; E4ORF1.6 had the
							#  stop-free 50.3. The call was cropped away and E4ORF1
							#  went uncalled. Same on PVII (740971.702) and PV
							#  (3386054.3).
							#
							#  Do NOT test for "any stop": a first version did, and
							#  an HSP that runs through the protein's own TERMINAL
							#  stop is the normal way a full CDS is called when
							#  downstream_ext is off -- the crop keeps everything up
							#  to and including that stop. Counting it as broken
							#  demoted the full-length profile: CR1A on 130310.191
							#  lost its stop codon, E4ORF5 on 130310.410 fell from
							#  137 aa to 79. The test must be the crop's own.
							my $deliverable = 1;
							if (! $stops_ok && $results->{hseq} =~ /\*/)
							{
								(my $pre_stop = $results->{hseq}) =~ s/\-//g;   # gaps stripped, as the caller does
								$pre_stop =~ s/\*.+//s;
								my $cov_kept = $qlen ? (length($pre_stop) / $qlen) : 1;
								$deliverable = 0 if $cov_kept < $cov_cutoff;   # same test as the crop
							}
							if ($deliverable)
							{
								$clean_bit = $results->{bit} if $results->{bit} > $clean_bit;
							}
						}
						$results = {};
					}
				}
			}
		}
	}
	return (\@data, $best_bit, $clean_bit);
}
###########################################################



##########################sub get_blastn_bit_##############
# Dig the bit score out of the json format blastn
  
# Start with something like this:
#	use JSON::XS;
#		open (IN, "blastn -query $rep_file -subject $s_file -evalue 0.5 -reward 2 -penalty -3 -word_size 11 -outfmt 13 -soft_masking false |"); 
#		my $blastn = decode_json(scalar read_file(\*IN));	
#
#
#  $bit_score = get_blastn_bit($json);
#----------------------------------------------------------
sub get_blastn_bit 
{
    my $blast = shift @_;
    my $best_bit = 0;
    
    # Check if BlastOutput2 exists and is an array reference
    return 0 unless $blast->{BlastOutput2} && ref($blast->{BlastOutput2}) eq 'ARRAY';
    
    # Iterate through each BlastOutput2 element
    for my $output (@{$blast->{BlastOutput2}}) 
    {
        next unless $output->{report} && $output->{report}->{results};
        
        my $results = $output->{report}->{results};
        next unless $results->{bl2seq} && ref($results->{bl2seq}) eq 'ARRAY';
        
        # Iterate through bl2seq array
        for my $bl2seq_item (@{$results->{bl2seq}}) 
        {
            next unless $bl2seq_item->{hits} && ref($bl2seq_item->{hits}) eq 'ARRAY';
            next if @{$bl2seq_item->{hits}} == 0; # Skip empty hits arrays
            
            # Iterate through hits
            for my $hit (@{$bl2seq_item->{hits}}) 
            {
                next unless $hit->{hsps} && ref($hit->{hsps}) eq 'ARRAY';
                
                # Iterate through hsps
                for my $hsp (@{$hit->{hsps}}) 
                {
                    if ($hsp->{bit_score} && $hsp->{bit_score} > $best_bit) 
                    {
                        $best_bit = $hsp->{bit_score};
                    }
                }
            }
        }
    }
    
    return $best_bit;
}
###########################################################



