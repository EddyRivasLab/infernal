#! /usr/bin/perl

# Test that every program that reads sequence or alignment data fails
# the run on a '*' (Easel's nonresidue symbol, not a valid RNA or DNA
# character), with exit status 1 and an error naming the sequence (or
# alignment row) and the position of the first '*'. Before, 1.1.5 and
# 1.2 aligned some such sequences, returned suboptimal alignments or
# crashed on others, built models from such alignments, and cmsearch
# and cmscan silently missed hits that contained a '*'.
#
#  1. cmalign: default, threaded, --hmm and --p7band; and a '*'
#     sequence among normal ones, which writes no alignment.
#  2. cmalign --mapali: an alignment row with a '*'.
#  3. cmbuild: a training alignment row with a '*'.
#  4. cmsearch: a '*' in a target past its first 100 kb window, serial
#     and threaded; the position is in the full target's coordinates.
#  5. cmscan: a '*' in a query.
#  6. cmcalibrate --gc: a '*' in the GC-content sequence file.
#
# Not covered: MPI.
#
# Usage:    ./itest35-refuse-star.pl <builddir> <srcdir> <tmpfile prefix>
# Example:  ./itest35-refuse-star.pl ..         ..       tmpfoo
#
# EPN, Thu Dec 31 2026 (w/Claude)
# brief 26_0821-248

BEGIN {
    $builddir = shift;
    $srcdir   = shift;
    $tmppfx   = shift;
}

use strict;
use warnings;

our ($builddir, $srcdir, $tmppfx);

for my $prog ("cmbuild", "cmalign", "cmsearch", "cmscan", "cmpress", "cmcalibrate") {
    if (! -x "$builddir/src/$prog") { die "FAIL: didn't find $prog binary in $builddir/src\n"; }
}

my $sto   = "$srcdir/testsuite/trna-2.sto";
my $cm    = "$tmppfx.cm";
my $ccm   = "$srcdir/testsuite/tRNA.c.cm";   # calibrated, for cmsearch and cmscan
my $star  = "$tmppfx.star.fa";
my $mixed = "$tmppfx.mixed.fa";
my $tgt   = "$tmppfx.tgt.fa";
my $ssto  = "$tmppfx.star.sto";
my $trna  = "GGCAGUAUAGGCCAGUGGAGGCCGUCUGUUUGCUAAGCAGAAGGUGGUGAUUCAACUCCACUUACUGCCU";
my $strna = substr($trna, 0, 19) . "*" . substr($trna, 20);   # '*' at position 20
my $msg   = "'\\*' is not a valid RNA or DNA character; found at";

`$builddir/src/cmbuild -F $cm $sto > /dev/null 2>&1`;
if ($? != 0) { die "FAIL: cmbuild failed\n"; }

writefile($star,  ">t1\n$strna\n");
writefile($mixed, ">t0\n$trna\n>t1\n$strna\n>t2\n$trna\n");

# target: 150,000 nt, then the tRNA with its '*' at 150,020, then 3000 nt;
# cmsearch reads windows of at most 100,000 nt, so the '*' is past the
# first window and its position must be reported in the target's coordinates
my $flank5 = "ACGU" x 37500;
my $flank3 = "ACGU" x 750;
writefile($tgt, ">tgt\n$flank5$strna$flank3\n");

# training alignment: '*' at column 11 of row DE6280 (position 11 of its sequence)
open(my $ifh, "<", $sto) || die "FAIL: couldn't open $sto\n";
my $alnstr = "";
my $done   = 0;
while (my $line = <$ifh>) {
    if (! $done && $line =~ /^(DE6280\s+)(\S+)$/) {
        my ($pre, $s) = ($1, $2);
        $line = $pre . substr($s, 0, 10) . "*" . substr($s, 11) . "\n";
        $done = 1;
    }
    $alnstr .= $line;
}
close $ifh;
if (! $done) { die "FAIL: didn't find row DE6280 in $sto\n"; }
writefile($ssto, $alnstr);

# 1. cmalign
for my $opts ("--cpu 0", "--cpu 2", "--cpu 0 --hmm", "--cpu 0 --p7band") {
    refused("cmalign $opts $cm $star",  qr/$msg position 20 of sequence t1/, 1);
    refused("cmalign $opts $cm $mixed", qr/$msg position 20 of sequence t1/, 1);
}
# 2. cmalign --mapali
refused("cmalign --cpu 0 --mapali $ssto $cm $mixed", qr/$msg column 11 \(sequence position 11\) of row DE6280 of alignment trna/, 1);
# 3. cmbuild
refused("cmbuild -F $tmppfx.star.cm $ssto", qr/$msg column 11 \(sequence position 11\) of row DE6280 of alignment trna/, 0);
# 4. cmsearch
for my $opts ("--cpu 0", "--cpu 2") {
    refused("cmsearch $opts $ccm $tgt", qr/$msg position 150020 of sequence tgt/, 0);
}
# 5. cmscan
`cp $ccm $tmppfx.scan.cm; $builddir/src/cmpress -F $tmppfx.scan.cm > /dev/null 2>&1`;
if ($? != 0) { die "FAIL: cmpress failed\n"; }
refused("cmscan --cpu 0 $tmppfx.scan.cm $star", qr/$msg position 20 of sequence t1/, 0);
# 6. cmcalibrate --gc
`cp $cm $tmppfx.cal.cm`;
refused("cmcalibrate --cpu 0 -L 0.01 --gc $star $tmppfx.cal.cm", qr/$msg position 20 of sequence t1/, 0);

unlink $cm, $star, $mixed, $tgt, $ssto, "$tmppfx.star.cm", "$tmppfx.cal.cm";
unlink glob("$tmppfx.scan.cm*");
print "ok\n";
exit 0;

sub writefile {
    my ($file, $text) = @_;
    open(my $fh, ">", $file) || die "FAIL: couldn't open $file\n";
    print $fh $text;
    close $fh;
}

# <cmd> (a program in $builddir/src, with its arguments) must exit 1 with
# an error matching <re>; if <no_aln>, it must print no alignment (only
# '#' header lines) on stdout
sub refused {
    my ($cmd, $re, $no_aln) = @_;
    my $out = "$tmppfx.out";
    my $err = "$tmppfx.err";
    `$builddir/src/$cmd > $out 2> $err`;
    my $rc = $?;
    open(my $fh, "<", $err) || die "FAIL: couldn't open $err\n";
    my $emsg = join("", <$fh>); close $fh;
    open(my $ofh, "<", $out) || die "FAIL: couldn't open $out\n";
    my $nbody = grep { ! /^#/ } <$ofh>; close $ofh;
    unlink $out, $err;
    if (($rc & 127) != 0) { die "FAIL: $cmd crashed (signal " . ($rc & 127) . "):\n$emsg"; }
    if (($rc >> 8) != 1)  { die "FAIL: $cmd exited " . ($rc >> 8) . ", expected 1:\n$emsg"; }
    if ($emsg !~ $re)     { die "FAIL: $cmd: unexpected error:\n$emsg"; }
    if ($no_aln && $nbody) { die "FAIL: $cmd printed $nbody lines of alignment\n"; }
}
