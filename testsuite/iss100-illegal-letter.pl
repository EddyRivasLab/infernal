#! /usr/bin/perl

# github issue 100 - cmsearch and cmalign silently accepted a letter
#                    that is not an RNA/DNA residue code (e.g. J) in
#                    a sequence file.
#
# They opened the sequence file in text mode and read it into digital
# sequences. On that path Easel counted residues with the text-mode
# map, which accepts any letter, and converted them with the
# alphabet's map, which skips letters it doesn't know. cmsearch
# dropped the letter, so hit coordinates after it were off by one;
# cmalign dropped it but still counted it, and aligned residues read
# from past the end of the sequence. Both now read the file in
# digital mode and stop with an "illegal character" error, as cmscan
# does.
#
# We use a tRNA with one extra leading residue. With an A, cmsearch
# must report the hit at 2..73 and cmalign must succeed. With a J,
# both must fail with "illegal character J"; for cmalign the J is in
# the middle of the first of two sequences.
#
# EPN, Thu Dec 17 2026 (w/Claude)
#

$usage = "perl iss100-illegal-letter.pl <cmsearch> <cmalign> <testsuite/tRNA.c.cm>\n";
if ($#ARGV != 2) { die "Wrong argument number.\n$usage"; }

$cmsearch = shift;
$cmalign  = shift;
$cmfile   = shift;
$ok       = 1;

$trna  = "GGAGCUAUAGCUCAAUGGCAGAGCGUUUGGCUGACAUCCAAAAGGUUAUGGGUUCGAUUCCCUUUAGCCCCA";
$trna2 = "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA";

if (! open(OUT, ">illegal-A.fa")) { $ok = 0; }
else { print OUT ">t1\nA$trna\n"; close(OUT); }
if (! open(OUT, ">illegal-J.fa")) { $ok = 0; }
else { print OUT ">t1\nJ$trna\n"; close(OUT); }
if (! open(OUT, ">illegal-J2.fa")) { $ok = 0; }
else { print OUT ">t1\n" . substr($trna, 0, 30) . "J" . substr($trna, 30) . "\n>second desc\n$trna2\n"; close(OUT); }

# control: valid extra residue; hit at 2..73
if ($ok) {
  $output = `$cmsearch --tblout illegal-A.tbl $cmfile illegal-A.fa 2>&1`;
  if ($? != 0) { $ok = 0; }
  $found = 0;
  if ($ok && open(TBL, "illegal-A.tbl")) {
    while($line = <TBL>) {
      if($line =~ /^\#/) { next; }
      @elA = split(/\s+/, $line);
      if($elA[0] eq "t1" && $elA[7] == 2 && $elA[8] == 73) { $found = 1; }
    }
    close(TBL);
  }
  if (! $found) { $ok = 0; }
}
if ($ok) {
  $output = `$cmalign $cmfile illegal-A.fa 2>&1`;
  if ($? != 0) { $ok = 0; }
}

# J: cmsearch and cmalign must fail with an illegal character error
if ($ok) {
  $output = `$cmsearch $cmfile illegal-J.fa 2>&1`;
  if ($? == 0)                              { $ok = 0; }
  if ($output !~ /illegal character J/)     { $ok = 0; }
}
if ($ok) {
  $output = `$cmalign $cmfile illegal-J2.fa 2>&1`;
  if ($? == 0)                              { $ok = 0; }
  if ($output !~ /illegal character J/)     { $ok = 0; }
}

foreach $tmpfile ("illegal-A.fa", "illegal-J.fa", "illegal-J2.fa", "illegal-A.tbl") {
  unlink $tmpfile if -e $tmpfile;
}
if ($ok) { print "ok\n";     exit 0; }
else     { print "FAILED\n"; exit 1; }
