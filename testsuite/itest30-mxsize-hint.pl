#! /usr/bin/perl

# Test the hints cmalign gives when a DP matrix would exceed --mxsize.
# --tau and --maxtau only shrink HMM-banded matrices, so they are not
# suggested for non-banded ones; -g is suggested only where local ends
# are on (it removes the local-end deck); --notrunc only for truncated
# alignment.
#
#  1. Non-banded truncated alignment, local: --mxsize, -g or --notrunc.
#  2. Non-banded truncated alignment, -g: --mxsize or --notrunc.
#  3. Non-banded alignment, --notrunc: --mxsize only.
#  4. HMM-banded truncated alignment with fixed bands (--fixedtau
#     --cyk), local: --mxsize, -g, --notrunc, --tau or --maxtau.
#
# Usage:    ./itest30-mxsize-hint.pl <builddir> <srcdir> <tmpfile prefix>
# Example:  ./itest30-mxsize-hint.pl ..         ..       tmpfoo
#
# EPN, Mon Dec 14 2026 (w/Claude)
# brief 26_0821-225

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

my $cm = "$tmppfx.cm";
my $fa = "$srcdir/testsuite/emitted-tRNA.fa";
`$builddir/src/cmbuild --hand -F $cm $srcdir/testsuite/trna-2.sto > /dev/null 2>&1`;
if ($? != 0) { die "FAIL: cmbuild failed\n"; }

refused("--nonbanded",              "local non-banded truncated", qr/\nUse --mxsize, -g or --notrunc\.\n/);
refused("-g --nonbanded",           "glocal non-banded truncated", qr/\nUse --mxsize or --notrunc\.\n/);
refused("--nonbanded --notrunc",    "non-banded", qr/ Use --mxsize \d+\.\n/);
refused("--fixedtau --cyk",         "local HMM-banded truncated", qr/\nUse --mxsize, -g, --notrunc, --tau or --maxtau\.\n/);

unlink $cm;
print "ok\n";
exit 0;

# cmalign <opts> --mxsize 0.01 must fail with a message matching <re>; non-banded ones must not suggest tau
sub refused {
    my ($opts, $subtest, $re) = @_;
    my $err = "$tmppfx.err";
    `$builddir/src/cmalign --cpu 0 --mxsize 0.01 $opts $cm $fa > /dev/null 2> $err`;
    my $rc = $?;
    open(my $fh, "<", $err) || die "FAIL: couldn't open $err\n";
    my $msg = join("", <$fh>); close $fh; unlink $err;
    if ($rc == 0)         { die "FAIL: $subtest: cmalign $opts --mxsize 0.01 didn't fail\n"; }
    if (($rc & 127) != 0) { die "FAIL: $subtest: cmalign $opts --mxsize 0.01 crashed\n"; }
    if ($msg !~ $re)      { die "FAIL: $subtest: cmalign $opts --mxsize 0.01 hint doesn't match $re:\n$msg"; }
    if ($opts =~ /--nonbanded/ && $msg =~ /--(max)?tau/) { die "FAIL: $subtest: non-banded refusal suggests tau:\n$msg"; }
}
