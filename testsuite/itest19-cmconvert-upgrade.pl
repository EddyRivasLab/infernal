#! /usr/bin/perl

# Test cmconvert's conversion of CMs in older formats (with a stored
# filter HMM) to the current format, INFERNAL1/e, deriving and
# calibrating the filter and HMM-only HMMs as cmbuild does; and the
# HP7/HP7A lines that record how the HMM-only HMM is derived. Converting
# is cmconvert's default (it was until brief 26_0821-223).
#
# 1. cmbuild -> cmconvert --outfmt 1/a -> cmconvert gives the
#    file cmbuild wrote (apart from DATE and COM lines), for a default
#    build, --p56, and non-default filter HMM calibration options,
#    which conversion reads from the cmbuild COM line. For --noss (zero
#    basepairs), cmbuild writes HP7 h3pri, but conversion gives HP7 ml,
#    as for an old-format 0-bp file, which an older cmbuild built as an
#    HMM; the CM's parameters are unchanged (brief 26_0821-182).
#    A 0-bp INFERNAL1/a file built by Infernal 1.1 upgrades to HP7 ml.
# 2. With --outfmt 1/a, an old-format CM stays in an old format;
#    --outfmt 1/e converts it, as the default does.
# 3. A calibrated INFERNAL1/a file upgrades to INFERNAL1/e, keeping its
#    CM parameters and cmcalibrate E-value parameters, and gaining a
#    null3-off set (NONULL3 lines) computed from them, so cmsearch
#    --nonull3 doesn't fall back to the null3-on set (brief
#    26_0823-032); cmsearch runs on it, default, --hmmonly and
#    --nonull3; upgrading the result changes nothing.
# 4. HP7 values written only by development versions (a2, a1) are
#    rejected: formats that were never released aren't supported.
# 5. A v1.0 file converts to INFERNAL1/e;
#    --cp9ascm writes INFERNAL1/e (no stored filter HMM), with no
#    cmcalibrate E-value parameters. (brief 26_0821-171) A calibrated
#    v1.0 file upgrades with its E-value parameters but no null3-off
#    set, so cmsearch --nonull3 on it warns that it falls back to the
#    null3-on set (brief 26_0823-035).
# 6. A CM built with cmbuild --prior <f> upgrades only with --prior <f>
#    (HP7 h3pri, as cmbuild wrote it) or --noprior (HP7 ml); with
#    neither, cmconvert fails with an error naming both, and writes
#    nothing else to stderr. --prior and --noprior are incompatible, and
#    don't apply to --outfmt 1/a. A v1.0 CM is handled the same way.
#    (brief 26_0821-179)
#
# Usage:    ./itest19-cmconvert-upgrade.pl <builddir> <srcdir> <tmpfile prefix>
# Example:  ./itest19-cmconvert-upgrade.pl ..         ..       tmpfoo
#
# briefs 26_0821-165/26_0821-223

BEGIN {
    $builddir = shift;
    $srcdir   = shift;
    $tmppfx   = shift;
}

use strict;
use warnings;

our ($builddir, $srcdir, $tmppfx);

for my $prog ("cmbuild", "cmconvert", "cmsearch") {
    if (! -x "$builddir/src/$prog") { die "FAIL: didn't find $prog binary in $builddir/src\n"; }
}
my $ali   = "$srcdir/testsuite/tRNA.sto";
my $old0bp = "$srcdir/testsuite/snR75.1p1.c.cm"; # INFERNAL1/a, as Infernal 1.1 wrote it
my $oldcm = "$srcdir/testsuite/4.1p1.c.cm";      # INFERNAL1/a, as Infernal 1.1 wrote it
my $v1p0cm = "$srcdir/testsuite/4.1p0.cm";
my $v1p0ccm = "$srcdir/testsuite/4.1p0.c.cm";   # calibrated v1.0 file
my $seqs  = "$srcdir/testsuite/1k-4.fa";
my $prifile = "$srcdir/testsuite/plus1.prior";
if (! -e $ali)   { die "FAIL: didn't find $ali\n"; }
if (! -e $oldcm) { die "FAIL: didn't find $oldcm\n"; }
if (! -e $old0bp) { die "FAIL: didn't find $old0bp\n"; }
if (! -e $v1p0cm) { die "FAIL: didn't find $v1p0cm\n"; }
if (! -e $v1p0ccm) { die "FAIL: didn't find $v1p0ccm\n"; }
if (first_line($oldcm)  !~ /^INFERNAL1\/a/) { die "FAIL: $oldcm is not an INFERNAL1/a file\n"; }
if (first_line($old0bp) !~ /^INFERNAL1\/a/) { die "FAIL: $old0bp is not an INFERNAL1/a file\n"; }
if (! -e $seqs)  { die "FAIL: didn't find $seqs\n"; }
if (! -e $prifile) { die "FAIL: didn't find $prifile\n"; }

my @tmpfiles = ();
sub tmp { my $f = "$tmppfx.$_[0]"; push @tmpfiles, $f; unlink $f if -e $f; return $f; }

# 1.
# [ tag, cmbuild options, HP7 cmbuild writes, HP7 after the round trip ]
my @builds = ( [ "default", "",                                      "h3pri", "h3pri" ],
               [ "p56",     "--p56",                                 "h3pri", "h3pri" ],
               [ "noss",    "--noss",                                "h3pri", "ml"    ],
               [ "calopts", "--EmN 20 --EvN 20 --ElfN 20 --Egcmult 1.5 --Eseed 7", "h3pri", "h3pri" ] );
foreach my $b (@builds) {
    my ($tag, $opts, $direct_hp7, $hp7) = @{$b};
    my $direct = tmp("$tag.cm");
    my $old    = tmp("$tag.1a.cm");
    my $up     = tmp("$tag.up.cm");
    `$builddir/src/cmbuild --cpu 1 -F $opts $direct $ali > /dev/null 2>&1`;
    if ($? != 0) { die "FAIL: subtest 1: cmbuild $opts failed\n"; }
    `$builddir/src/cmconvert --outfmt 1/a $direct > $old 2> /dev/null`;
    if ($? != 0) { die "FAIL: subtest 1: cmconvert --outfmt 1/a ($tag) failed\n"; }
    if (first_line($old) !~ /^INFERNAL1\/a/) { die "FAIL: subtest 1: --outfmt 1/a ($tag) didn't write INFERNAL1/a\n"; }
    `$builddir/src/cmconvert --cpu 1 $old > $up 2> /dev/null`;
    if ($? != 0) { die "FAIL: subtest 1: cmconvert ($tag) failed\n"; }
    if (first_line($up) !~ /^INFERNAL1\/e/) { die "FAIL: subtest 1: cmconvert ($tag) didn't write INFERNAL1/e\n"; }
    if ((header_value($direct, "HP7") // "") ne $direct_hp7) { die "FAIL: subtest 1: ($tag) cmbuild's HP7 is not $direct_hp7\n"; }
    if ($hp7 eq $direct_hp7) {
        # cmbuild records its E-values' source (EVSOURCE ECM_N3ON); the
        # 1/a file written by this version can't, so the converted CM
        # has no record for them (brief 26_0823-043)
        if (grep { /^EVSOURCE ECM_N3ON / } read_lines($up)) { die "FAIL: subtest 1: converted CM ($tag) has a null3-on EVSOURCE record\n"; }
        if (stripped_n3on($direct) ne stripped($up)) { die "FAIL: subtest 1: upgraded CM ($tag) differs from cmbuild's\n"; }
    }
    elsif (join("", state_lines($direct)) ne join("", state_lines($up))) { die "FAIL: subtest 1: upgraded CM ($tag) parameters differ from cmbuild's\n"; }
    my $hp7line = header_value($up, "HP7");
    if (! defined $hp7line || $hp7line ne $hp7) { die "FAIL: subtest 1: ($tag) HP7 is not $hp7\n"; }
    if (defined header_value($up, "HP7A") != ($hp7 eq "h3pri")) { die "FAIL: subtest 1: ($tag) HP7A line should be present iff HP7 is h3pri\n"; }
}

# a 0-bp file built by Infernal 1.1
my $up0bp = tmp("snR75.up.cm");
`$builddir/src/cmconvert --cpu 1 $old0bp > $up0bp 2> /dev/null`;
if ($? != 0) { die "FAIL: subtest 1: cmconvert of a 1.1 0-bp CM failed\n"; }
if ((header_value($up0bp, "HP7") // "") ne "ml") { die "FAIL: subtest 1: 1.1 0-bp CM upgraded to HP7 other than ml\n"; }
if (join("", state_lines($old0bp)) ne join("", state_lines($up0bp))) { die "FAIL: subtest 1: 1.1 0-bp CM parameters changed\n"; }

# 2.
my $plain = tmp("4.plain.cm");
`$builddir/src/cmconvert --outfmt 1/a $oldcm > $plain 2> /dev/null`;
if ($? != 0) { die "FAIL: subtest 2: cmconvert --outfmt 1/a failed\n"; }
if (first_line($plain) =~ /^INFERNAL1\/e/) { die "FAIL: subtest 2: cmconvert --outfmt 1/a wrote INFERNAL1/e\n"; }
my $exp1e = tmp("4.outfmt1e.cm");
`$builddir/src/cmconvert --cpu 1 --outfmt 1/e $oldcm > $exp1e 2> /dev/null`;
if ($? != 0) { die "FAIL: subtest 2: cmconvert --outfmt 1/e failed\n"; }

# 3.
my $up4  = tmp("4.up.cm");
my $up4b = tmp("4.up2.cm");
`$builddir/src/cmconvert --cpu 1 $oldcm > $up4 2> /dev/null`;
if ($? != 0) { die "FAIL: subtest 3: cmconvert failed\n"; }
if (stripped($up4) ne stripped($exp1e)) { die "FAIL: subtest 2: --outfmt 1/e and the default convert differently\n"; }
my @fmt = grep { /^INFERNAL1/ } read_lines($up4);
if (scalar(@fmt) != 4 || grep { ! /^INFERNAL1\/e/ } @fmt) { die "FAIL: subtest 3: expected 4 INFERNAL1/e CMs\n"; }
if (join("", ecm_values($oldcm)) ne join("", ecm_values($up4))) { die "FAIL: subtest 3: E-value lines changed\n"; }
if (join("", state_lines($oldcm)) ne join("", state_lines($up4))) { die "FAIL: subtest 3: CM parameters changed\n"; }
if (scalar(grep { /^ECM_N3OFF_(LC|GC|LI|GI) / } read_lines($up4)) != 16) { die "FAIL: subtest 3: expected 4 ECM_N3OFF lines per CM\n"; }
foreach my $opts ("", "--hmmonly", "--nonull3") {
    my $out = `$builddir/src/cmsearch --cpu 0 $opts $up4 $seqs 2>&1`;
    if ($? != 0) { die "FAIL: subtest 3: cmsearch $opts on the upgraded CM failed\n"; }
    if ($out =~ /WARNING: --nonull3/) { die "FAIL: subtest 3: cmsearch --nonull3 fell back to null3-on E-value parameters\n"; }
}
`$builddir/src/cmconvert $up4 > $up4b 2> /dev/null`;
if ($? != 0) { die "FAIL: subtest 3: cmconvert of a current-format CM failed\n"; }
if (stripped($up4) ne stripped($up4b)) { die "FAIL: subtest 3: upgrading a current-format CM changed it\n"; }

# 4.
my $direct = "$tmppfx.default.cm";
my $a2     = tmp("a2.cm");
my $a1     = tmp("a1.cm");
write_lines($a2, map { s/^HP7(\s+)h3pri/HP7$1a2/r } read_lines($direct));
`$builddir/src/cmconvert $a2 > /dev/null 2>&1`;
if ($? == 0) { die "FAIL: subtest 4: HP7 a2 file not rejected\n"; }
write_lines($a1, map { s/^HP7(\s+)h3pri/HP7$1a1/r } grep { ! /^HP7A / } read_lines($direct));
`$builddir/src/cmconvert $a1 > /dev/null 2>&1`;
if ($? == 0) { die "FAIL: subtest 4: HP7 a1 file not rejected\n"; }

# 5.
my $v1     = tmp("v1p0.cm");
my $v1up   = tmp("v1p0.up.cm");
my $cp9    = tmp("cp9.cm");
`$builddir/src/cmconvert $v1p0cm > $v1 2> /dev/null`;
if ($? != 0) { die "FAIL: subtest 5: cmconvert of a v1.0 file failed\n"; }
`$builddir/src/cmconvert --outfmt 1/e $v1p0cm > $v1up 2> /dev/null`;
if ($? != 0) { die "FAIL: subtest 5: cmconvert --outfmt 1/e of a v1.0 file failed\n"; }
if (grep { /^INFERNAL1/ && ! /^INFERNAL1\/e/ } read_lines($v1)) { die "FAIL: subtest 5: v1.0 file not converted to INFERNAL1/e\n"; }
if (stripped($v1) ne stripped($v1up)) { die "FAIL: subtest 5: v1.0 conversion differs from --outfmt 1/e's\n"; }
my $v1cup = tmp("v1p0.c.up.cm");
`$builddir/src/cmconvert --cpu 1 $v1p0ccm > $v1cup 2> /dev/null`;
if ($? != 0) { die "FAIL: subtest 5: cmconvert of a calibrated v1.0 file failed\n"; }
if (scalar(grep { /^ECM_N3ON_(LC|GC|LI|GI) / } read_lines($v1cup)) != 16) { die "FAIL: subtest 5: calibrated v1.0 file lost its E-value parameters\n"; }
if (grep { /^ECM_N3OFF_/ } read_lines($v1cup)) { die "FAIL: subtest 5: calibrated v1.0 file got a null3-off set\n"; }
my $v1out = `$builddir/src/cmsearch --cpu 0 --nonull3 $v1cup $seqs 2>&1`;
if ($? != 0) { die "FAIL: subtest 5: cmsearch --nonull3 on the converted v1.0 CM failed\n"; }
if ($v1out !~ /WARNING: --nonull3.*E-values may be too low/) { die "FAIL: subtest 5: cmsearch --nonull3 on the converted v1.0 CM didn't warn of its fallback\n"; }
`$builddir/src/cmconvert --cp9ascm $oldcm > $cp9 2> /dev/null`;
if ($? != 0) { die "FAIL: subtest 5: cmconvert --cp9ascm failed\n"; }
if (grep { /^INFERNAL1/ && ! /^INFERNAL1\/e/ } read_lines($cp9)) { die "FAIL: subtest 5: --cp9ascm didn't write INFERNAL1/e\n"; }
if (grep { /^ECM/ } read_lines($cp9)) { die "FAIL: subtest 5: --cp9ascm CM has cmcalibrate E-value parameters\n"; }
`$builddir/src/cmsearch --cpu 0 --hmmonly $cp9 $seqs > /dev/null 2>&1`;
if ($? != 0) { die "FAIL: subtest 5: cmsearch --hmmonly on the --cp9ascm CMs failed\n"; }

# 6.
my $pdirect = tmp("pri.cm");
my $pold    = tmp("pri.1a.cm");
my $pout    = tmp("pri.up.cm");
my $perr    = tmp("pri.err");
`$builddir/src/cmbuild --cpu 1 -F --prior $prifile $pdirect $ali > /dev/null 2>&1`;
if ($? != 0) { die "FAIL: subtest 6: cmbuild --prior failed\n"; }
`$builddir/src/cmconvert --outfmt 1/a $pdirect > $pold 2> /dev/null`;
if ($? != 0) { die "FAIL: subtest 6: cmconvert --outfmt 1/a failed\n"; }
`$builddir/src/cmconvert --cpu 1 $pold > $pout 2> $perr`;
if ($? == 0) { die "FAIL: subtest 6: cmconvert of a --prior CM without --prior or --noprior didn't fail\n"; }
if (-s $pout) { die "FAIL: subtest 6: the failed cmconvert wrote output\n"; }
check_prior_error($perr, "--prior <f>", "--noprior");
`$builddir/src/cmconvert --cpu 1 --prior $prifile $pold > $pout 2> $perr`;
if ($? != 0) { die "FAIL: subtest 6: --prior failed\n"; }
if (-s $perr) { die "FAIL: subtest 6: --prior wrote to stderr\n"; }
if (grep { /^EVSOURCE ECM_N3ON / } read_lines($pout)) { die "FAIL: subtest 6: converted --prior CM has a null3-on EVSOURCE record\n"; }
if (stripped_n3on($pdirect) ne stripped($pout)) { die "FAIL: subtest 6: --prior CM differs from cmbuild's\n"; }
if ((header_value($pout, "HP7") // "") ne "h3pri") { die "FAIL: subtest 6: --prior HP7 is not h3pri\n"; }
`$builddir/src/cmconvert --cpu 1 --noprior $pold > $pout 2> $perr`;
if ($? != 0) { die "FAIL: subtest 6: --noprior failed\n"; }
if (-s $perr) { die "FAIL: subtest 6: --noprior wrote to stderr\n"; }
if ((header_value($pout, "HP7") // "") ne "ml") { die "FAIL: subtest 6: --noprior HP7 is not ml\n"; }
`$builddir/src/cmconvert --prior $prifile --noprior $pold > /dev/null 2>&1`;
if ($? == 0) { die "FAIL: subtest 6: --prior with --noprior not rejected\n"; }
`$builddir/src/cmconvert --outfmt 1/a --noprior $pold > /dev/null 2> $perr`;
if ($? == 0 || slurp_err($perr) !~ /--prior and --noprior apply to converting/) { die "FAIL: subtest 6: --noprior with --outfmt 1/a not rejected\n"; }
# a v1.0 CM whose cmbuild command had --prior
my $v1pri  = tmp("v1p0.pri.cm");
write_lines($v1pri, map { s/^BCOM(\s+)\S+/BCOM$1cmbuild --prior my.prior/r } read_lines($v1p0cm));
`$builddir/src/cmconvert --cpu 1 $v1pri > $pout 2> $perr`;
if ($? == 0) { die "FAIL: subtest 6: default conversion of a v1.0 --prior CM didn't fail\n"; }
check_prior_error($perr, "--prior <f>", "--noprior");
`$builddir/src/cmconvert --cpu 1 --noprior $v1pri > $pout 2> $perr`;
if ($? != 0) { die "FAIL: subtest 6: --noprior of a v1.0 --prior CM failed\n"; }
if (-s $perr) { die "FAIL: subtest 6: --noprior of a v1.0 --prior CM wrote to stderr\n"; }
if (grep { /^HP7 / && ! /^HP7\s+ml\s*$/ } read_lines($pout)) { die "FAIL: subtest 6: v1.0 --noprior HP7 is not ml\n"; }

foreach my $f (@tmpfiles) { unlink $f if -e $f; }
print "ok\n";
exit 0;

sub read_lines  { my ($f) = @_; open(my $fh, "<", $f) || die "FAIL: couldn't open $f\n"; my @l = <$fh>; close $fh; return @l; }
sub write_lines { my ($f, @l) = @_; open(my $fh, ">", $f) || die "FAIL: couldn't open $f\n"; print $fh @l; close $fh; }
sub first_line  { my @l = read_lines($_[0]); return (scalar(@l) > 0) ? $l[0] : ""; }
# stderr holds only cmconvert's error, which names the two ways out
sub check_prior_error {
    my ($f, $opt1, $opt2) = @_;
    my @l = grep { /\S/ } read_lines($f);
    if (scalar(@l) != 2 || $l[0] !~ /^Error: CM \S+ was built with cmbuild --prior/) { die "FAIL: subtest 6: unexpected stderr from a --prior CM:\n@l"; }
    if (index($l[1], "Use $opt1 ") != 0 || index($l[1], " $opt2 ") < 0)          { die "FAIL: subtest 6: error doesn't name $opt1 and $opt2:\n@l"; }
}
sub slurp_err   { return join("", read_lines($_[0])); }
# (null3-off E-value lines and their EVSOURCE record too: the INFERNAL1/a
# intermediate can't store cmbuild's null3-off E-value set, so converting
# can't restore it)
sub stripped    { return join("", grep { ! /^(DATE|COM|ECM_N3OFF_\S+) / && ! /^EVSOURCE ECM_N3OFF / } read_lines($_[0])); }
# as stripped(), also without the null3-on EVSOURCE record: for a CM
# cmbuild wrote, compared to its conversion from a 1/a file written by
# this version, which can't carry the record (brief 26_0823-043)
sub stripped_n3on { return join("", grep { ! /^EVSOURCE ECM_N3ON / } split(/^/, stripped($_[0]))); }
# the null3-on E-value lines as "<mode> <values>": 1/a's ECMxx and 1/e's
# ECM_N3ON_xx lines carry the same values (brief 26_0821-224)
sub ecm_values  { return map { /^ECM(?:_N3ON_)?([LG][CI])\s+(.*)$/ ? "$1 $2\n" : () } read_lines($_[0]); }
sub header_value {
    my ($f, $tag) = @_;
    foreach my $l (read_lines($f)) { if ($l =~ /^\Q$tag\E\s+(.*?)\s*$/) { return $1; } if ($l =~ /^CM\s*$/) { last; } }
    return undef;
}
# CM state lines (not node lines, whose trailing columns depend on the format)
sub state_lines {
    my ($f) = @_;
    my $in = 0; my @s = ();
    foreach my $l (read_lines($f)) {
        if ($l =~ /^CM\s*$/) { $in = 1; next; }
        if ($l =~ /^\/\//)   { $in = 0; next; }
        if ($in && $l !~ /\[ /) { push @s, $l; }
    }
    return @s;
}
