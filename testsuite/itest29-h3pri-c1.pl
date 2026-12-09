#! /usr/bin/perl

# Test the glocal Forward lambda that cmbuild gives the HMM-only search
# HMM (EHP7GF) of an entropy-modified CM with basepairs: the h3pri
# block's lambda times the filter's lambda over the --p7ml block's
# lambda for the same filter (h3pri_c1_lambda_scale()).
#
# 1. cmbuild --enone on Vault.sto (relative entropy above the default
#    target; filter from the entropy-modified block): EHP7GF lambda
#    0.33206 (the h3pri block alone gives 0.31927).
# 2. cmbuild --ere 0.3 on Vault.sto (a lower-entropy CM in the
#    lower-entropy block's domain): EHP7GF lambda 0.55648 (h3pri block
#    alone 0.54716).
# 3. A default build is not corrected: EHP7GF lambda 0.53690.
# 4. The CMs from 1 and 2, written in INFERNAL1/a and converted back with
#    cmconvert --upgrade, get the same EFP7GF and EHP7GF lines as cmbuild
#    wrote.
#
# Usage:    ./itest29-h3pri-c1.pl <builddir> <srcdir> <tmpfile prefix>
# Example:  ./itest29-h3pri-c1.pl ..         ..       tmpfoo
#
# EPN, Wed Dec  9 2026 (w/Claude)
# brief 26_0824-110

BEGIN {
    $builddir = shift;
    $srcdir   = shift;
    $tmppfx   = shift;
}

use strict;
use warnings;

our ($builddir, $srcdir, $tmppfx);

for my $prog ("cmbuild", "cmconvert") {
    if (! -x "$builddir/src/$prog") { die "FAIL: didn't find $prog binary in $builddir/src\n"; }
}
my $aln = "$srcdir/testsuite/Vault.sto";
if (! -e $aln) { die "FAIL: didn't find $aln\n"; }

my @tmpfiles = ();
sub tmp { my $f = "$tmppfx.$_[0]"; push @tmpfiles, $f; unlink $f if -e $f; return $f; }
my $err = tmp("err");

my @cases = (["--enone",  0.33206, 1],
             ["--ere 0.3", 0.55648, 1],
             ["",          0.53690, 0]);
my $i = 0;
foreach my $c (@cases) {
  my ($opts, $lexp, $do_up) = @$c;
  my $desc = ($opts eq "") ? "default" : $opts;
  $i++;
  my ($cm, $out) = (tmp("$i.cm"), tmp("$i.out"));
  `$builddir/src/cmbuild --cpu 1 $opts -F $cm $aln > $out 2> $err`;
  if ($? != 0) { die "FAIL: subtest $i: cmbuild $desc failed:\n" . slurp($err); }
  my ($lambda) = map { /^EHP7GF\s+\S+\s+(\S+)/ ? $1 : () } read_lines($cm);
  if (! defined $lambda || abs($lambda - $lexp) > 0.0005) { die "FAIL: subtest $i: cmbuild $desc EHP7GF lambda " . (defined $lambda ? $lambda : "missing") . ", expected $lexp\n"; }
  next if ! $do_up;
  # 4.
  my ($cm1a, $cmup) = (tmp("$i.1a.cm"), tmp("$i.up.cm"));
  `$builddir/src/cmconvert --outfmt 1/a $cm > $cm1a 2> $err`;
  if ($? != 0) { die "FAIL: subtest 4 ($desc): cmconvert --outfmt 1/a failed:\n" . slurp($err); }
  `$builddir/src/cmconvert --cpu 1 --upgrade $cm1a > $cmup 2> $err`;
  if ($? != 0) { die "FAIL: subtest 4 ($desc): cmconvert --upgrade failed:\n" . slurp($err); }
  if (hmmstats($cmup) ne hmmstats($cm)) { die "FAIL: subtest 4 ($desc): cmconvert --upgrade EFP7GF/EHP7GF differ from cmbuild's:\n" . hmmstats($cm) . hmmstats($cmup); }
}

foreach my $f (@tmpfiles) { unlink $f if -e $f; }
print "ok\n";
exit 0;

sub read_lines { my ($f) = @_; open(my $fh, "<", $f) || die "FAIL: couldn't open $f\n"; my @l = <$fh>; close $fh; return @l; }
sub slurp      { return join("", read_lines($_[0])); }
sub hmmstats   { return join("", grep { $_ =~ /^(EFP7GF|EHP7GF)\s/ } read_lines($_[0])); }
