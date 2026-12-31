#! /usr/bin/perl

# Test that cmalign fails a sequence with no residues with one clear
# error (exit status 1) instead of aborting in a band deriver.
# --p7band and --hmm --p7kmerchain-fbvit used to abort (exit 134) with
# an exception from p7_GTrace().
#
# Sequences: an empty record; records of only nonresidue (*), gap (.)
# or missing-data (~) symbols. An Easel that rejects . and ~ in
# unaligned formats fails those two records with a parse error
# instead, which is also accepted. A '*' record fails with the error
# for a '*' (itest35 tests that error in full).
#
#  1. CM alignment: default, --p7band, serial and threaded.
#  2. HMM-only alignment: --hmm, --hmm --p7kmerchain --p7kmerchain-fbvit,
#     serial and threaded.
#  3. An empty sequence among normal ones: the run fails the same way
#     and writes no alignment.
#  4. An empty sequence in the second block (after 10,000 sequences),
#     with -o: the run fails before aligning the first block, so no
#     per-sequence scores are printed and no tmpfile is left behind.
#
# Not covered: MPI, and sequences with residues and gap symbols mixed.
#
# Usage:    ./itest32-cmalign-empty-seq.pl <builddir> <srcdir> <tmpfile prefix>
# Example:  ./itest32-cmalign-empty-seq.pl ..         ..       tmpfoo
#
# EPN, Mon Dec 28 2026 (w/Claude)
# brief 26_0821-245

BEGIN {
    $builddir = shift;
    $srcdir   = shift;
    $tmppfx   = shift;
}

use strict;
use warnings;

our ($builddir, $srcdir, $tmppfx);

for my $prog ("cmbuild", "cmalign") {
    if (! -x "$builddir/src/$prog") { die "FAIL: didn't find $prog binary in $builddir/src\n"; }
}

my $cm    = "$tmppfx.cm";
my $empty = "$tmppfx.empty.fa";
my $mixed = "$tmppfx.mixed.fa";
my $star  = "$tmppfx.star.fa";
my $gap   = "$tmppfx.gap.fa";
my $miss  = "$tmppfx.miss.fa";
my $twoblk = "$tmppfx.twoblk.fa";
`$builddir/src/cmbuild -F $cm $srcdir/testsuite/trna-2.sto > /dev/null 2>&1`;
if ($? != 0) { die "FAIL: cmbuild failed\n"; }

open(my $efh, ">", $empty) || die "FAIL: couldn't open $empty\n";
print $efh ">empty\n";
close $efh;
open(my $mfh, ">", $mixed) || die "FAIL: couldn't open $mixed\n";
print $mfh ">tRNA-1\nGGCAGUAUAGGCCAGUGGAGGCCGUCUGUUUGCUAAGCAGAAGGUGGUGAUUCAACUCCACUUACUGCCU\n";
print $mfh ">empty\n";
print $mfh ">tRNA-1b\nGGCAGUAUAGGCCAGUGGAGGCCGUCUGUUUGCUAAGCAGAAGGUGGUGAUUCAACUCCACUUACUGCCU\n";
close $mfh;
open(my $tfh, ">", $twoblk) || die "FAIL: couldn't open $twoblk\n";
for my $i (1..10000) { print $tfh ">tRNA-$i\nGGCAGUAUAGGCCAGUGGAGGCCGUCUGUUUGCUAAGCAGAAGGUGGUGAUUCAACUCCACUUACUGCCU\n"; }
print $tfh ">empty\n";
close $tfh;
for my $pair ([$star, "***"], [$gap, "..."], [$miss, "~~~"]) {
    open(my $fh, ">", $pair->[0]) || die "FAIL: couldn't open $pair->[0]\n";
    print $fh ">empty\n$pair->[1]\n";
    close $fh;
}

for my $cpu ("--cpu 0", "--cpu 2") {
    refused("$cpu",                                         $empty);
    refused("$cpu --p7band",                                $empty);
    refused("$cpu --hmm",                                   $empty);
    refused("$cpu --hmm --p7kmerchain --p7kmerchain-fbvit", $empty);
    refused("$cpu",                                         $mixed);
    refused("$cpu --hmm",                                   $mixed);
    for my $opts ("$cpu", "$cpu --p7band", "$cpu --hmm --p7kmerchain --p7kmerchain-fbvit") {
        refused($opts, $star, 0, 1);
        refused($opts, $gap,  1);
        refused($opts, $miss, 1);
    }
}

for my $opts ("--cpu 0", "--cpu 0 --hmm") {
    my $ntmp0 = ntmpfiles();
    refused("$opts -o $tmppfx.sto", $twoblk);
    my $ntmp1 = ntmpfiles();
    if ($ntmp1 != $ntmp0) { die "FAIL: cmalign $opts -o on $twoblk left a tmpfile behind\n"; }
    unlink "$tmppfx.sto";
}

unlink $cm, $empty, $mixed, $star, $gap, $miss, $twoblk;
print "ok\n";
exit 0;

# number of cmalign tmpfiles (esl_tmpfile_named(): "esltmp" + 6 characters) in the cwd;
# the test harness's own files (<tmpfile prefix>.*) can also start with "esltmp"
sub ntmpfiles {
    opendir(my $dh, ".") || die "FAIL: couldn't open cwd\n";
    my $n = grep { /^esltmp\w{6}$/ } readdir($dh);
    closedir $dh;
    return $n;
}

# cmalign <opts> on <seqfile> must exit 1 with the no-residues error (or, if <parse_ok>,
# a sequence file parse error; if <star_ok>, the '*' error) and print nothing but '#'
# header lines (no alignment, no scores)
sub refused {
    my ($opts, $seqfile, $parse_ok, $star_ok) = @_;
    my $out = "$tmppfx.out";
    my $err = "$tmppfx.err";
    `$builddir/src/cmalign $opts $cm $seqfile > $out 2> $err`;
    my $rc = $?;
    open(my $fh, "<", $err) || die "FAIL: couldn't open $err\n";
    my $msg = join("", <$fh>); close $fh;
    open(my $ofh, "<", $out) || die "FAIL: couldn't open $out\n";
    my $nbody = grep { ! /^#/ } <$ofh>; close $ofh;
    unlink $out, $err;
    if (($rc & 127) != 0) { die "FAIL: cmalign $opts on $seqfile crashed (signal " . ($rc & 127) . "):\n$msg"; }
    if (($rc >> 8) != 1)  { die "FAIL: cmalign $opts on $seqfile exited " . ($rc >> 8) . ", expected 1:\n$msg"; }
    my $ok = ($msg =~ /sequence empty has no residues; cmalign cannot align an empty sequence/);
    if ($parse_ok && $msg =~ /Parse failed \(sequence file/) { $ok = 1; }
    if ($star_ok  && $msg =~ /sequence empty has a '\*' at position 1;/) { $ok = 1; }
    if (! $ok)            { die "FAIL: cmalign $opts on $seqfile: unexpected error:\n$msg"; }
    if ($nbody)           { die "FAIL: cmalign $opts on $seqfile printed $nbody lines of alignment or scores\n"; }
}
