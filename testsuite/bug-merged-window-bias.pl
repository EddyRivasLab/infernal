#! /usr/bin/perl

# A strong hit lost because the window containing it was merged with
# neighboring windows and the merged window failed the glocal Forward
# composition bias filter (F4b).
#
# In the cmsearch/cmscan pipeline, windows that survive the local
# Forward filter are merged with any overlapping or adjacent
# survivors before the glocal Forward filter (F4) and its bias
# filter (F4b). F4b's bias score is computed over the whole merged
# window, so on AT-rich sequence a strong hit merged with AT-rich
# neighboring windows can be rejected although it passes on its own.
# pli_p7_env_def() now splits such a merged window (> 2W, F4 P <=
# 1e-3, fails F4b) into pieces of length 2W and scores the pieces
# instead. --noF4bsplit turns the split off.
#
# bug-merged-window-bias.cm is the LSU_trypano_mito model (Rfam
# RF02546), built from the Rfam seed alignment with cmbuild and
# calibrated with cmcalibrate. bug-merged-window-bias.fa is GenBank
# OP278005.1, the 43,331-nt partial kinetoplast maxicircle of
# Trypanoplasma borreli (30.6% GC; 13.5% GC around the 12S rRNA
# gene). Its 12S rRNA gene (annotated <4202..>5378) is hit at
# 5036..5370 (+) with about 64 bits (E ~ 1e-15), but with the split
# turned off the hit is lost: its window is merged with an AT-rich
# neighbor, and the merged window passes F4 and fails F4b. Infernal
# 1.1.5 loses it the same way.
#
# We check that (1) the default search reports the 12S hit with
# E <= 1e-10, and (2) the same search with --noF4bsplit does not.
# Check (2) makes sure the fixture still exercises the split: if a
# future pipeline change finds the hit without it, replace the
# fixture rather than drop the check.
#
# EPN, Fri Dec 11 2026 (w/Claude)
#

$usage = "perl bug-merged-window-bias.pl <cmsearch> <testsuite/bug-merged-window-bias.cm> <testsuite/bug-merged-window-bias.fa>\n";
if ($#ARGV != 2) { die "Wrong argument number.\n$usage"; }

$cmsearch = shift;
$cmfile   = shift;
$seqfile  = shift;
$ok       = 1;
$tbl_a    = "bug-merged-window-bias.a.tbl";
$tbl_b    = "bug-merged-window-bias.b.tbl";

# the 12S rRNA gene; a hit counts if it overlaps >= 90% of it on the + strand
$gene_from = 5036;
$gene_to   = 5370;
$max_E     = 1e-10;

if ($ok) {
  $output = `$cmsearch --tblout $tbl_a $cmfile $seqfile 2>&1`;
  if ($? != 0 || $output !~ /\n\# CPU/) { $ok = 0; }
}
if ($ok) {
  $output = `$cmsearch --noF4bsplit --tblout $tbl_b $cmfile $seqfile 2>&1`;
  if ($? != 0 || $output !~ /\n\# CPU/) { $ok = 0; }
}
if ($ok) {
  if (! found_gene($tbl_a)) { $ok = 0; } # (1) default finds the gene
  if (  found_gene($tbl_b)) { $ok = 0; } # (2) without the split it is lost
}

foreach $tmpfile ($tbl_a, $tbl_b) {
  unlink $tmpfile if -e $tmpfile;
}
if ($ok) { print "ok\n";     exit 0; }
else     { print "FAILED\n"; exit 1; }

# found_gene(<tblout file>): return 1 if a + strand hit with
# E <= $max_E covers >= 90% of $gene_from..$gene_to, else 0
sub found_gene {
  my ($file) = @_;
  my ($line, @el, $from, $to, $overlap);
  open(TBL, $file) || return 0;
  while ($line = <TBL>) {
    next if ($line =~ /^\#/);
    next if ($line !~ /\S/);
    @el = split(/\s+/, $line);
    # columns: seq from (7), seq to (8), strand (9), E-value (15)
    next if ($el[9] ne "+");
    next if ($el[15] > $max_E);
    ($from, $to) = ($el[7], $el[8]);
    $overlap = (($to < $gene_to) ? $to : $gene_to) - (($from > $gene_from) ? $from : $gene_from) + 1;
    if ($overlap >= 0.9 * ($gene_to - $gene_from + 1)) { close(TBL); return 1; }
  }
  close(TBL);
  return 0;
}
