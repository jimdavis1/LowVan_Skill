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

my $tool_version;
eval {
    require LowVanVersion;
    $tool_version = LowVanVersion::get_version();
};
if ($@ || !$tool_version) { $tool_version = "dev"; }

my $program_description = <<'END_DESCRIPTION';
get_selenoprotein_features.pl -- recover selenoproteins whose in-frame UGA is a
selenocysteine codon, not a stop.

D9 (Jim, 12 Dec 2026): "build a special feature module that fixes the
selenocysteine the same way that we would fix the transcript edit. We keep the
DNA sequence, we blast it, we correct the UGA."

So this is the transcript-edit stage's shape with a different correction. A
curated reference CDS is held in DNA, blastn finds it in the genome, and the
matched region is translated reading the ONE designated in-frame UGA as 'U'.

WHY A STAGE IS NEEDED AT ALL. A gene caller meeting the UGA does one of three
things, and never the right one. Measured in this family's own deposits:

  * molluscum MC066L (PMID 9417017) -- 4 deposits: 2 full-length 220 aa WITH U,
    and 2 of 147 aa. The 147-aa form is not ragged: it is codons 74-220. The
    caller abandoned the real start at the codon-64 UGA and restarted at the
    next Met, throwing away 73 residues and the selenocysteine with them.
  * fowlpox FPV064 (PMID 17169995) -- one deposit, 42 aa, an exact truncation at
    the codon-43 UGA. The full-length protein is absent from BV-BRC entirely.
    ~20 further records split the locus into a 43-aa and a 133-aa CDS.

One UGA, three different wrong answers -- an upstream fragment, a downstream
fragment, and a two-CDS split -- and never the protein.

THE SITE IS CONSERVED, WHICH IS WHY THIS IS SAFE. Both genes are glutathione
peroxidases and both carry the Sec in the same catalytic context:

    MC066L  L I E N V A S L U G S T V R E Y      Sec at codon 64
    FPV064  I F V N V A S E U R L A D R N Y K    Sec at codon 43
              . . N V A S . U

A sequencing error would not place a stop in the conserved catalytic motif of
two different viruses in two different genera.

WHAT IS CHECKED BEFORE A CALL IS MADE. The emitted protein must carry exactly
ONE internal stop; it must sit at the codon the reference nominates (within
--sec_margin codons, allowing for indels); and the length must fall inside the
feature's own min_len/max_len. Anything else is refused with a reason on stderr
rather than guessed at -- a second in-frame stop means this is not the clean
readthrough the reference describes.
END_DESCRIPTION

my $default_data_dir = $ENV{LOWVAN_DATA_DIR} // "/home/jjdavis/bin/Viral_Annotation";

my ($help, $tmp);
my ($opt, $usage) = describe_options(
    "\n$program_description\nUsage: %c %o",
    ["input|i=s"        => "Input GTO"],
    ["output|o=s"       => "Output GTO"],
    ["id|p=i"           => "Minimum BLASTn percent identity (D = 70)", { default => 70 }],
    ["cov|c=i"          => "Minimum BLASTn percent query coverage (D = 60)", { default => 60 }],
    ["e_val|e=f"        => "Maximum BLASTn evalue (D = 1e-5)", { default => 1e-5 }],
    ["sec_margin|m=i"   => "How far, in codons, the observed in-frame stop may sit from the reference's nominated Sec codon (D = 5)", { default => 5 }],
    ["threads|a=i"      => "Threads for the BLASTN (D = 24)", { default => 24 }],
    ["json|j=s"         => "Full path to the JSON opts file", { default => "$default_data_dir/Viral_PSSM.json" }],
    ["dir|d=s"          => "Full path to the curated selenoprotein references", { default => "$default_data_dir/Selenoproteins" }],
    ["tmp|t=s"          => "Declare name for temp dir (D = randomly named in cwd)"],
    ["help|h"           => "Show this help message", { shortcircuit => 1 }],
    ["version|v"        => "Show version information", { shortcircuit => 1 }],
    ["debug|b"          => "Enable debugging"],
);

if ($opt->version) { print "get_selenoprotein_features.pl version $tool_version\n"; exit 0; }
print $usage->text and exit if $opt->help;
die($usage->text) if @ARGV != 0;

if ($opt->tmp) { $tmp = $opt->tmp; }
else { $tmp = File::Temp->newdir(CLEANUP => ($opt->debug ? 0 : 1)) }
print STDERR "Tempdir=$tmp\n" if $opt->debug;

my $dir = $opt->dir;

my $genome_in = GenomeTypeObject->create_from_file($opt->input);
$genome_in or die "Error reading and parsing input";

#  A GTO with no features is not an error: the genome routed to a module and
#  matched none of its profiles. Passing it through is the right answer, and
#  dying here would take annotate_viral_genome.pl down with exit 255 and leave a
#  zero-byte output, making a correctly routed genome look unrouted.
unless ($genome_in->{features}->[0])
{
    print STDERR "No features in GTO; nothing to correct, passing it through\n";
    $genome_in->destroy_to_file($opt->output);
    exit 0;
}

my $base = getcwd;

my $fam = $genome_in->{viral_family};
$fam or die "GTO has no viral_family field (not annotated by LowVan?)\n";

my $json = decode_json(read_file($opt->json));

my @to_analyze;
foreach my $prot (keys %{$json->{$fam}->{features}})
{
    my $f = $json->{$fam}->{features}->{$prot};
    next unless (defined $f->{special} && $f->{special} eq "selenoprotein");
    push @to_analyze, [$prot, $f->{anno}, $f->{feature_type} // 'CDS',
                       $f->{gene_symbol}, $f->{sec_codon}, $f->{min_len}, $f->{max_len}];
}

unless (scalar @to_analyze)
{
    print STDERR "No selenoprotein features declared for $fam; passing through\n";
    $genome_in->destroy_to_file($opt->output);
    exit 0;
}

print STDERR "\n\nSearching for selenoproteins\n------------------------------------\n";
print STDERR "\n$fam detected from GTO\n\n";

mkdir($tmp);
chdir($tmp);

my $contigs = $genome_in->{id} . "." . "contigs";
$genome_in->write_contigs_to_file($contigs);

#  Index the contigs once, by id, so a hit can be cut out without re-reading.
my %CTG;
for my $c (@{$genome_in->{contigs}}) { $CTG{$c->{id}} = $c->{dna}; }

my $make_db = run("makeblastdb -dbtype nucl -in $contigs >/dev/null");
print STDERR "get_selenoprotein_features: makeblastdb failed with rc=$?\n" unless $make_db;

my $event = {
    tool_name      => "LowVan Selenoprotein Features",
    tool_version   => $tool_version,
    execution_time => scalar gettimeofday,
};
my $event_id = $genome_in->add_analysis_event($event);

my @emit;

for my $i (0 .. $#to_analyze)
{
    my ($name, $anno, $ft, $symbol, $sec, $min_len, $max_len) = @{$to_analyze[$i]};
    print STDERR "\tAnalyzing $name (Sec at reference codon $sec)\n";

    my $query = "$dir/$fam/$name.fasta";
    unless (-s $query)
    {
        print STDERR "\tSkipped: no reference at $query\n";
        next;
    }

    #  Tabular output on purpose. The transcript-edit stage needs the full JSON
    #  because it inspects a gap inside the alignment; here the whole reference
    #  is one CDS and all that is wanted is where it landed.
    my @parms = ("-query", $query, "-db", $contigs,
                 "-evalue", $opt->e_val, "-reward", 2, "-penalty", -3,
                 "-word_size", 11, "-soft_masking", "false", "-dust", "no",
                 "-perc_identity", $opt->id, "-qcov_hsp_perc", $opt->cov,
                 "-num_threads", $opt->threads, "-max_hsps", 1,
                 "-outfmt", "6 sseqid pident length qstart qend sstart send bitscore");

    my $out = "";
    run(["blastn", @parms], ">", \$out, "2>", "$name.blastn.stderr.txt");

    unless (length $out)
    {
        print STDERR "\tNot found: no blastn hit at >=" . $opt->id . "% id over >=" . $opt->cov . "% of the reference\n";
        next;
    }

    #  Best by bit score.
    my @rows = sort { (split /\t/, $b)[7] <=> (split /\t/, $a)[7] } grep { /\S/ } split /\n/, $out;
    my ($sid, $pid, $alen, $qs, $qe, $ss, $se, $bits) = split /\t/, $rows[0];

    my $dna = $CTG{$sid};
    unless (defined $dna) { print STDERR "\tSkipped: contig $sid not in GTO\n"; next; }

    #  Walk the subject span back to the reference's own start and out to its
    #  end, so a hit that does not quite reach the termini still yields the
    #  whole CDS. qs/qe are 1-based on the reference.
    my $qlen = -s $query ? do { my $q = read_file($query); $q =~ s/^>.*\n//; $q =~ s/\s+//g; length $q } : 0;
    my ($lo, $hi, $strand);
    if ($ss <= $se) { $strand = '+'; $lo = $ss - ($qs - 1); $hi = $se + ($qlen - $qe); }
    else            { $strand = '-'; $hi = $ss + ($qs - 1); $lo = $se - ($qlen - $qe); }

    if ($lo < 1 || $hi > length($dna))
    {
        print STDERR "\tRejected: the reference runs off the end of contig $sid ($lo..$hi)\n";
        next;
    }

    my $cds = substr($dna, $lo - 1, $hi - $lo + 1);
    $cds = &gjoseqlib::complement_DNA_seq($cds) if ($strand eq '-');

    if (length($cds) % 3)
    {
        print STDERR "\tRejected: recovered span is " . length($cds) . " nt, not a whole number of codons\n";
        next;
    }

    my $prot = &gjoseqlib::translate_seq($cds);
    $prot =~ s/\*$//;                      # a terminal stop is the real one

    my @stops;
    while ($prot =~ /\*/g) { push @stops, pos($prot); }

    if (!@stops)
    {
        print STDERR "\tRejected: no in-frame stop at all -- this is not the readthrough the reference describes\n";
        next;
    }
    if (@stops > 1)
    {
        print STDERR "\tRejected: " . scalar(@stops) . " internal stops (codons " . join(",", @stops) . "); a selenoprotein readthrough has exactly one\n";
        next;
    }

    my $at = $stops[0];
    if (abs($at - $sec) > $opt->sec_margin)
    {
        print STDERR "\tRejected: the internal stop is at codon $at but the reference puts Sec at $sec (margin " . $opt->sec_margin . ")\n";
        next;
    }

    my $codon = uc substr($cds, ($at - 1) * 3, 3);
    unless ($codon eq 'TGA')
    {
        print STDERR "\tRejected: codon $at is $codon, not TGA -- only UGA encodes selenocysteine\n";
        next;
    }

    #  The correction itself.
    substr($prot, $at - 1, 1) = 'U';

    my $len = length $prot;
    if ((defined $min_len && $len < $min_len) || (defined $max_len && $len > $max_len))
    {
        print STDERR "\tRejected: corrected protein is $len aa, outside the declared window $min_len..$max_len\n";
        next;
    }

    print STDERR "\tCorrected $name: $len aa, UGA at codon $at read as Sec, $pid% id to the reference\n";

    my $location = ($strand eq '+')
        ? [[$sid, $lo, '+', $hi - $lo + 1]]
        : [[$sid, $hi, '-', $hi - $lo + 1]];

    push @emit, {
        type     => $ft,
        location => $location,
        aa       => $prot,
        product  => $anno,
        symbol   => $symbol,
        pssm     => [["LOWVAN", "$fam.$name.1", $anno, "LowVan Selenoprotein Features"]],
    };
}

if (@emit)
{
    for my $d (@emit)
    {
        my $p = {
            -id                  => $genome_in->new_feature_id($d->{type}),
            -type                => $d->{type},
            -location            => $d->{location},
            -analysis_event_id   => $event_id,
            -annotator           => 'LowVan Selenoprotein Feature',
            -protein_translation => $d->{aa},
            -function            => $d->{product},
            -family_assignments  => $d->{pssm},
        };
        if (defined $d->{symbol} && $d->{symbol} ne '')
        {
            $p->{-alias_pairs} = [[gene => $d->{symbol}]];
        }
        $genome_in->add_feature($p);
    }
}
else
{
    print STDERR "No selenoproteins recovered; passing the GTO through\n";
}

chdir($base);
$genome_in->destroy_to_file($opt->output);
