#! /usr/bin/perl

# Test the INFERNAL1/e E-value parameter records: per-mode presence,
# the ECM_N3ON_xx / ECM_N3OFF_xx lines, per-mode EVSOURCE source
# records, cmcalibrate's guard against replacing E-value parameters,
# and the skipped F1F2F3CUT line.
#
#  1. A 1/e file written by a development build (F1F2F3CUT line, the
#     old ECMxx line names, no EVSOURCE) is read; F1F2F3CUT, with any
#     values, is skipped and never written; the E-value lines are
#     written with their new names.
#  2. cmcalibrate's guard, per mode: E-value parameters of unknown
#     source need --replace-fastcal or --replace-cmcalibrate;
#     cmcalibrate's own need --replace-cmcalibrate, and its record shows
#     its settings; fastcal's need --replace-fastcal, and the refusal
#     translates the record's tokens into words; another program's need
#     either; a CM whose modes come from several sources needs the
#     option for each, and the refusal lists each source with its modes;
#     modes the CM doesn't carry need no option; --nonull3 checks the
#     null3-off set only; a CM without E-value parameters needs neither.
#     A refused run leaves the file as it was.
#  3. cmconvert of a calibrated Infernal 1.1 INFERNAL1/a file records
#     "cmcalibrate 1.1" as the source of all four modes, and the
#     null3-off set it computes from them as fastcal's, derived from
#     the null3-on set; a 1/a file written by this version gets no
#     record for its E-values; --outfmt 1/a writes 1.1's ECMxx lines,
#     as they were.
#  4. Round trips: ASCII -> binary -> ASCII, and cmpress's .i1m read
#     back, keep every present mode of both sets, the EVSOURCE records,
#     and the absence of the missing modes; full, partial and empty sets,
#     and a set whose modes have different sources or none.
#  5. Odd files: a duplicate E-value line (under either name) and
#     overlapping or invalid EVSOURCE mode lists are format errors; the
#     old NONULL3_xx names read as ECM_N3OFF_xx; an EVSOURCE line for an
#     unknown set is skipped; a record for a mode the CM doesn't carry is
#     dropped; a CM with only some modes can't be written as INFERNAL1/a.
#  6. Searches: cmsearch and cmscan need the modes the search uses and
#     name the first missing one; --nonull3 uses the null3-off set only
#     if it has every mode the search needs, else falls back with a note;
#     a CM with only the null3-off set works with --nonull3 alone;
#     cmscan fails on a missing mode at model load, from the .i1f file,
#     whatever the query.
#
# Usage:    ./itest29-evalue-source-modes.pl <builddir> <srcdir> <tmpfile prefix>
# Example:  ./itest29-evalue-source-modes.pl ..         ..       tmpfoo
#
# EPN, Mon Dec  7 2026 (w/Claude)
# briefs 26_0821-223/26_0821-224

BEGIN {
    $builddir = shift;
    $srcdir   = shift;
    $tmppfx   = shift;
}

use strict;
use warnings;

our ($builddir, $srcdir, $tmppfx);

for my $prog ("cmbuild", "cmcalibrate", "cmconvert", "cmpress", "cmscan", "cmsearch", "cmstat") {
    if (! -x "$builddir/src/$prog") { die "FAIL: didn't find $prog binary in $builddir/src\n"; }
}
my $devcm = "$srcdir/testsuite/tRNA.c.cm";   # 1/e from a development build: F1F2F3CUT line, old ECMxx lines, no EVSOURCE
my $lib1a = "$srcdir/testsuite/4.1p1.c.cm";  # INFERNAL1/a, calibrated by Infernal 1.1
my $sto   = "$srcdir/testsuite/tRNA.sto";
my $seqs  = "$srcdir/testsuite/emitted-tRNA.fa";
foreach my $f ($devcm, $lib1a, $sto, $seqs) { if (! -e $f) { die "FAIL: didn't find $f\n"; } }
if (! grep { /^F1F2F3CUT/ } read_lines($devcm)) { die "FAIL: $devcm has no F1F2F3CUT line\n"; }
if (  grep { /^EVSOURCE/  } read_lines($devcm)) { die "FAIL: $devcm has an EVSOURCE line\n"; }
if (scalar(grep { /^ECM[LG][CI] / } read_lines($devcm)) != 4) { die "FAIL: $devcm doesn't have 4 ECMxx lines\n"; }

my @tmpfiles = ();
sub tmp { my $f = "$tmppfx.$_[0]"; push @tmpfiles, $f; unlink $f if -e $f; return $f; }
my $out = tmp("out");
my $L   = "-L 0.01";

# 1. development-build 1/e file
my $cm1 = tmp("dev.cm");
run("cmconvert -a $devcm > $cm1", "subtest 1: cmconvert of a development-build 1/e file failed");
if (grep { /^F1F2F3CUT/ } read_lines($cm1)) { die "FAIL: subtest 1: cmconvert wrote F1F2F3CUT\n"; }
if (grep { /^EVSOURCE/  } read_lines($cm1)) { die "FAIL: subtest 1: cmconvert invented an EVSOURCE record\n"; }
my @l1 = map { /^(\S+)/ ? $1 : () } grep { /^ECM/ } read_lines($cm1);
if (join(",", @l1) ne "ECM_N3ON_LC,ECM_N3ON_GC,ECM_N3ON_LI,ECM_N3ON_GI") { die "FAIL: subtest 1: E-value lines not written with their new names: @l1\n"; }
my $cut = tmp("cut.cm");
write_lines($cut, map { s/^F1F2F3CUT.*$/F1F2F3CUT 0.01 0.001 0.0001/r } read_lines($devcm));
run("cmconvert -a $cut > $out", "subtest 1: cmconvert of a file with F1F2F3CUT values failed");
if (stripped($out) ne stripped($cm1)) { die "FAIL: subtest 1: F1F2F3CUT values changed the CM read\n"; }

# 2. cmcalibrate's guard
my $c2 = tmp("c2.cm");
`cp $devcm $c2`;
refused("cmcalibrate $L $c2", $c2, "subtest 2a", "unknown source", "--replace-fastcal or --replace-cmcalibrate");
run("cmcalibrate $L --replace-fastcal $c2 > $out", "subtest 2a: cmcalibrate --replace-fastcal of an unknown-source CM failed");
my @rec = grep { /^EVSOURCE/ } read_lines($c2);
if (scalar(@rec) != 1 || $rec[0] !~ /^EVSOURCE ECM_N3ON LC,GC,LI,GI cmcalibrate \S+ -L 0\.01 --seed 181 --gtailn 250 --ltailn 750 --beta 1e-15$/) { die "FAIL: subtest 2a: bad EVSOURCE record: @rec\n"; }
if (line_index($c2, "^EVSOURCE ECM_N3ON ") != line_index($c2, "^ECM_N3ON_LC") - 1) { die "FAIL: subtest 2a: EVSOURCE ECM_N3ON isn't just before the ECM_N3ON_ lines\n"; }

refused("cmcalibrate $L $c2", $c2, "subtest 2b", "earlier cmcalibrate run \\(\\S+ -L 0\\.01 --seed 181", "--replace-cmcalibrate");
refused("cmcalibrate $L --replace-fastcal $c2", $c2, "subtest 2b", "earlier cmcalibrate run", "--replace-cmcalibrate");
run("cmcalibrate $L --seed 7 --replace-cmcalibrate $c2 > $out", "subtest 2b: cmcalibrate --replace-cmcalibrate failed");
if (! grep { /^EVSOURCE ECM_N3ON LC,GC,LI,GI cmcalibrate \S+ -L 0\.01 --seed 7 / } read_lines($c2)) { die "FAIL: subtest 2b: record not updated\n"; }

my $fc = tmp("fc.cm");
write_lines($fc, map { s/^EVSOURCE ECM_N3ON .*$/EVSOURCE ECM_N3ON LC,GC,LI,GI fastcal 1.2 wgt-df/r } read_lines($c2));
refused("cmcalibrate $L $fc", $fc, "subtest 2c", "cmbuild's fast calibration \\(Infernal 1\\.2, default weighting\\)", "--replace-fastcal");
# the closing note on fast calibration comes with a fastcal or unknown-source refusal, not a cmcalibrate one
if (refusal_text("cmcalibrate $L $fc")  !~ /typically within a few-fold of a full\ncmcalibrate run's\./) { die "FAIL: subtest 2c: no fast-calibration note for a fastcal CM\n"; }
if (refusal_text("cmcalibrate $L $c2")  =~ /typically within a few-fold/)                             { die "FAIL: subtest 2c: fast-calibration note for a cmcalibrate CM\n"; }
refused("cmcalibrate $L --replace-cmcalibrate $fc", $fc, "subtest 2c", "fast calibration", "--replace-fastcal");
run("cmcalibrate $L --replace-fastcal $fc > $out", "subtest 2c: cmcalibrate --replace-fastcal of a fastcal CM failed");

my $ot = tmp("other.cm");
write_lines($ot, map { s/^EVSOURCE ECM_N3ON .*$/EVSOURCE ECM_N3ON LC,GC,LI,GI futuretool 9 --x/r } read_lines($c2));
run("cmconvert -a $ot > $out", "subtest 2d: cmconvert of an unknown-program record failed");
if (! grep { /^EVSOURCE ECM_N3ON LC,GC,LI,GI futuretool 9 --x$/ } read_lines($out)) { die "FAIL: subtest 2d: unknown-program record not kept\n"; }
refused("cmcalibrate $L $ot", $ot, "subtest 2d", "from futuretool 9 --x", "--replace-fastcal or --replace-cmcalibrate");
run("cmcalibrate $L --replace-cmcalibrate $ot > $out", "subtest 2d: cmcalibrate --replace-cmcalibrate of an unknown-program CM failed");

# --nonull3 writes, and checks, the null3-off set only
run("cmcalibrate $L --nonull3 $c2 > $out", "subtest 2e: cmcalibrate --nonull3 of a CM without null3-off E-values failed");
if (! grep { /^EVSOURCE ECM_N3OFF LC,GC,LI,GI cmcalibrate / } read_lines($c2)) { die "FAIL: subtest 2e: no EVSOURCE ECM_N3OFF record\n"; }
if (! grep { /^EVSOURCE ECM_N3ON LC,GC,LI,GI cmcalibrate \S+ -L 0\.01 --seed 7 / } read_lines($c2)) { die "FAIL: subtest 2e: --nonull3 changed the ECM_N3ON record\n"; }
if (line_index($c2, "^EVSOURCE ECM_N3OFF ") != line_index($c2, "^ECM_N3OFF_LC") - 1) { die "FAIL: subtest 2e: EVSOURCE ECM_N3OFF isn't just before the ECM_N3OFF_ lines\n"; }
refused("cmcalibrate $L --nonull3 $c2", $c2, "subtest 2e", "null3 off", "--replace-cmcalibrate");

# no E-value parameters: nothing needed. cmbuild writes fastcal's
# predicted ones, with their record; strip both for a CM without any
my $bld = tmp("bld.cm");
my $raw = tmp("raw.cm");
run("cmbuild -F $bld $sto > $out", "subtest 2f: cmbuild failed");
if (! grep { /^EVSOURCE ECM_N3ON LC,GC,LI,GI fastcal \S+ wgt-df$/ } read_lines($bld)) { die "FAIL: subtest 2f: no fastcal EVSOURCE ECM_N3ON record from cmbuild\n"; }
if (! grep { /^EVSOURCE ECM_N3OFF LC,GC,LI,GI fastcal \S+ wgt-df drv-ECM_N3ON$/ } read_lines($bld)) { die "FAIL: subtest 2f: no fastcal EVSOURCE ECM_N3OFF record from cmbuild\n"; }
write_lines($raw, grep { ! /^(ECM|EVSOURCE)/ } read_lines($bld));
if (grep { /^ECM/ } read_lines($raw)) { die "FAIL: subtest 2f: E-value parameters left in the stripped CM\n"; }
run("cmcalibrate $L $raw > $out", "subtest 2f: cmcalibrate of a CM without E-values failed");

# --forecast writes nothing, so isn't refused
run("cmcalibrate --forecast $c2 > $out", "subtest 2g: cmcalibrate --forecast was refused");

# per mode: a set whose modes come from different sources (GI: none)
my $mix = tmp("mix.cm");
write_lines($mix, map { /^EVSOURCE ECM_N3ON / ? ("EVSOURCE ECM_N3ON LC,LI fastcal 1.2 wgt-df cls-0bp\n", "EVSOURCE ECM_N3ON GC cmcalibrate 1.2 -L 1 --seed 3 --gtailn 250 --ltailn 750 --beta 1e-15\n") : ($_) } read_lines($c2));
refused("cmcalibrate $L $mix", $mix, "subtest 2h",
        "CM \\S+: E-value parameters for local CYK and local Inside from cmbuild's fast calibration \\(Infernal 1\\.2, default weighting, predictor for models without base pairs\\);\\n +for glocal CYK from an earlier cmcalibrate run \\(1\\.2 -L 1 --seed 3 [^)]*\\);\\n +for glocal Inside of unknown source\\.\\n",
        "--replace-fastcal and --replace-cmcalibrate");
refused("cmcalibrate $L --replace-fastcal $mix",     $mix, "subtest 2h", "for glocal CYK from an earlier cmcalibrate run", "--replace-cmcalibrate");
refused("cmcalibrate $L --replace-cmcalibrate $mix", $mix, "subtest 2h", "for local CYK and local Inside from cmbuild's fast calibration", "--replace-fastcal");
run("cmcalibrate $L --replace-fastcal --replace-cmcalibrate $mix > $out", "subtest 2h: cmcalibrate with both options of a mixed-source CM failed");
@rec = grep { /^EVSOURCE ECM_N3ON / } read_lines($mix);
if (scalar(@rec) != 1 || $rec[0] !~ /^EVSOURCE ECM_N3ON LC,GC,LI,GI cmcalibrate /) { die "FAIL: subtest 2h: records not merged into one line: @rec\n"; }
# a mode the CM doesn't carry is filled without an option: only LC, LI (fastcal) present
my $fill = tmp("fill.cm");
write_lines($fill, map { s/^EVSOURCE ECM_N3ON .*$/EVSOURCE ECM_N3ON LC,GC,LI,GI fastcal 1.2 wgt-ere cls-short drv-ECM_N3OFF zz-9/r } grep { ! /^ECM_N3ON_G[CI] / } read_lines($fc));
refused("cmcalibrate $L $fill", $fill, "subtest 2h", "CM \\S+: E-value parameters from cmbuild's fast calibration \\(Infernal 1\\.2, entropy-modified weighting, predictor for short models, derived from the null3-off parameters, zz-9\\)\\.\\n", "--replace-fastcal");
if (refusal_text("cmcalibrate $L $fill") =~ /glocal (CYK|Inside)/) { die "FAIL: subtest 2h: refusal names a mode the CM doesn't carry\n"; }
run("cmcalibrate $L --replace-fastcal $fill > $out", "subtest 2h: cmcalibrate --replace-fastcal of a CM with local modes only failed");
if (scalar(grep { /^ECM_N3ON_[LG][CI] / } read_lines($fill)) != 4) { die "FAIL: subtest 2h: absent modes not filled\n"; }
# a converted Infernal 1.1 record (version only)
my $o11 = tmp("o11.cm");
write_lines($o11, map { s/^EVSOURCE ECM_N3ON .*$/EVSOURCE ECM_N3ON LC,GC,LI,GI cmcalibrate 1.1/r } read_lines($fc));
refused("cmcalibrate $L $o11", $o11, "subtest 2h", "from cmcalibrate in Infernal 1\\.1 \\(settings not recorded\\)", "--replace-cmcalibrate");

# 3. cmconvert of a calibrated INFERNAL1/a file
my $up = tmp("up.cm");
run("cmconvert --cpu 1 $lib1a > $up", "subtest 3: cmconvert of a 1/a file failed");
my $nup = scalar(grep { /^EVSOURCE ECM_N3ON LC,GC,LI,GI cmcalibrate 1\.1$/ } read_lines($up));
my $nm  = scalar(grep { /^INFERNAL1\/e/ } read_lines($up));
if ($nm < 1 || $nup != $nm) { die "FAIL: subtest 3: $nup of $nm upgraded CMs record cmcalibrate\n"; }
# the null3-off set cmconvert computes from it is fastcal's, derived from the null3-on set
my $noff = scalar(grep { /^EVSOURCE ECM_N3OFF LC,GC,LI,GI fastcal \S+ drv-ECM_N3ON$/ } read_lines($up));
if ($noff != $nm) { die "FAIL: subtest 3: $noff of $nm upgraded CMs record their computed null3-off set\n"; }
# --outfmt 1/a writes 1.1's ECMxx lines, as they were in the 1.1 file
my $back = tmp("back.cm");
run("cmconvert --outfmt 1/a $up > $back", "subtest 3: cmconvert --outfmt 1/a failed");
if (join("", grep { /^(ECM|EVSOURCE|NONULL3)/ } read_lines($back)) ne join("", grep { /^ECM/ } read_lines($lib1a))) { die "FAIL: subtest 3: --outfmt 1/a changed the E-value lines\n"; }
# a 1/a file written by this version (here, of a fast-calibrated CM) gets no
# record for its E-values; only the null3-off set computed from them has one
my $fc1a = tmp("fc1a.cm");
run("cmconvert --outfmt 1/a $fc > $fc1a", "subtest 3: cmconvert --outfmt 1/a of a fastcal CM failed");
if (! grep { /^INFERNAL1\/a \[1\.1/ } read_lines($lib1a)) { die "FAIL: subtest 3: $lib1a header isn't 1.1's\n"; }
if (  grep { /^INFERNAL1\/a \[1\.1/ } read_lines($fc1a))  { die "FAIL: subtest 3: this version wrote a 1.1 header; subtest needs updating\n"; }
run("cmconvert $fc1a > $out", "subtest 3: cmconvert of a 1/a file written by this version failed");
if (grep { /^EVSOURCE ECM_N3ON / } read_lines($out)) { die "FAIL: subtest 3: a 1/a file written by this version was labeled\n"; }
if (! grep { /^EVSOURCE ECM_N3OFF LC,GC,LI,GI fastcal \S+ drv-ECM_N3ON$/ } read_lines($out)) { die "FAIL: subtest 3: computed null3-off set not recorded\n"; }
if (scalar(grep { /^ECM_N3ON_/ } read_lines($out)) != 4) { die "FAIL: subtest 3: E-value lines lost\n"; }

# 4. round trips, full / partial / empty sets
my $full = $c2; # both sets, both records
my $part = tmp("part.cm");
write_lines($part, grep { ! /^(ECM_N3ON_G[CI]|ECM_N3OFF_(GC|GI|LI)) / } read_lines($c2));
my $none = tmp("none.cm");
write_lines($none, grep { ! /^(ECM|EVSOURCE)/ } read_lines($c2));
my $multi = tmp("multi.cm"); # null3-on: LC,LI fastcal, GC cmcalibrate, GI no record
write_lines($multi, map { /^EVSOURCE ECM_N3ON / ? ("EVSOURCE ECM_N3ON LI,LC fastcal 1.2 wgt-df\n", "EVSOURCE ECM_N3ON GC cmcalibrate 1.2 -L 1\n") : ($_) } read_lines($c2));
foreach my $f ($full, $part, $none, $multi) {
    my $a0  = tmp("rt.a0"); my $bin = tmp("rt.bin"); my $a1 = tmp("rt.a1"); my $a2 = tmp("rt.a2"); my $pr = tmp("rt.pr");
    run("cmconvert -a $f > $a0",   "subtest 4: cmconvert -a failed");
    run("cmconvert -b $f > $bin",  "subtest 4: cmconvert -b failed");
    run("cmconvert -a $bin > $a1", "subtest 4: cmconvert -a of the binary file failed");
    if (stripped($a0) ne stripped($a1)) { die "FAIL: subtest 4: ASCII -> binary -> ASCII changed $f\n"; }
    `cp $f $pr`;
    run("cmpress -F $pr > $out", "subtest 4: cmpress failed");
    push @tmpfiles, map { "$pr.$_" } ("i1m", "i1i", "i1f", "i1p", "i1hf", "i1hp");
    run("cmconvert -a $pr.i1m > $a2", "subtest 4: cmconvert -a of the pressed .i1m file failed");
    if (stripped($a0) ne stripped($a2)) { die "FAIL: subtest 4: cmpress round trip changed $f\n"; }
}
my @pl = map { /^(\S+)/ ? $1 : () } grep { /^(ECM|EVSOURCE)/ } read_lines($part);
if (join(",", @pl) ne "EVSOURCE,ECM_N3ON_LC,ECM_N3ON_LI,EVSOURCE,ECM_N3OFF_LC") { die "FAIL: subtest 4: partial-set fixture is wrong: @pl\n"; }
# records name only the modes the CM carries; modes with one record share a line, in order LC, GC, LI, GI
run("cmconvert -a $part > $out", "subtest 4: cmconvert -a of the partial set failed");
@rec = grep { /^EVSOURCE/ } read_lines($out);
if (scalar(@rec) != 2 || $rec[0] !~ /^EVSOURCE ECM_N3ON LC,LI cmcalibrate / || $rec[1] !~ /^EVSOURCE ECM_N3OFF LC cmcalibrate /) { die "FAIL: subtest 4: partial-set records wrong: @rec\n"; }
run("cmconvert -a $multi > $out", "subtest 4: cmconvert -a of the multi-source set failed");
@rec = grep { /^EVSOURCE ECM_N3ON / } read_lines($out);
if (join("", @rec) ne "EVSOURCE ECM_N3ON LC,LI fastcal 1.2 wgt-df\nEVSOURCE ECM_N3ON GC cmcalibrate 1.2 -L 1\n") { die "FAIL: subtest 4: multi-source records wrong: @rec\n"; }

# 5. odd files
my $odd = tmp("odd.cm");
write_lines($odd, map { /^EVSOURCE ECM_N3ON / ? ($_, $_) : ($_) } read_lines($c2));
fails("cmconvert -a $odd", "subtest 5", "EVSOURCE ECM_N3ON lines overlap: more than one lists (LC|GC|LI|GI)");
write_lines($odd, map { /^EVSOURCE ECM_N3ON / ? ("EVSOURCE ECM_N3ON LC,GI fastcal 1.2\n", "EVSOURCE ECM_N3ON GC,GI fastcal 1.2\n") : ($_) } read_lines($c2));
fails("cmconvert -a $odd", "subtest 5", "EVSOURCE ECM_N3ON lines overlap: more than one lists GI");
foreach my $bad ("LC,LC", "LC,XX", "LC,", "lc") {
    write_lines($odd, map { s/^EVSOURCE ECM_N3ON LC,GC,LI,GI /EVSOURCE ECM_N3ON $bad /r } read_lines($c2));
    fails("cmconvert -a $odd", "subtest 5", "Invalid mode list \"\Q$bad\E\" on EVSOURCE ECM_N3ON line");
}
write_lines($odd, map { /^ECM_N3ON_LC/ ? ($_, $_) : ($_) } read_lines($c2));
fails("cmconvert -a $odd", "subtest 5", "Duplicate ECM_N3ON_LC line");
# the old names: ECMxx and NONULL3_xx read as ECM_N3ON_xx and ECM_N3OFF_xx; the same mode under both names is an error
write_lines($odd, map { /^ECM_N3ON_LC/ ? ($_, s/^ECM_N3ON_LC/ECMLC/r) : ($_) } read_lines($c2));
fails("cmconvert -a $odd", "subtest 5", "Duplicate ECM_N3ON_LC line \\(given as ECMLC\\)");
write_lines($odd, map { /^ECM_N3OFF_GI/ ? ($_, s/^ECM_N3OFF_GI/NONULL3_GI/r) : ($_) } read_lines($c2));
fails("cmconvert -a $odd", "subtest 5", "Duplicate ECM_N3OFF_GI line \\(given as NONULL3_GI\\)");
write_lines($odd, map { s/^ECM_N3ON_(\S+)/ECM$1/r =~ s/^ECM_N3OFF_(\S+)/NONULL3_$1/r } read_lines($c2));
if (! grep { /^NONULL3_LC / } read_lines($odd)) { die "FAIL: subtest 5: old-name fixture is wrong\n"; }
run("cmconvert -a $odd > $out", "subtest 5: a 1/e file with the old E-value line names wasn't read");
if (stripped($out) ne stripped_conv($c2)) { die "FAIL: subtest 5: the old E-value line names read differently\n"; }
# an unknown set word (and the set words of an earlier development version) is skipped
write_lines($odd, map { /^EVSOURCE ECM_N3ON / ? ("EVSOURCE NULL2 LC cmcalibrate 9.9\n", "EVSOURCE ECM fastcal x\n", $_) : ($_) } read_lines($c2));
run("cmconvert -a $odd > $out", "subtest 5: an EVSOURCE line for an unknown set wasn't skipped");
if (stripped($out) ne stripped_conv($c2)) { die "FAIL: subtest 5: an EVSOURCE line for an unknown set changed the CM\n"; }
write_lines($odd, grep { ! /^ECM/ } read_lines($c2));
run("cmconvert -a $odd > $out", "subtest 5: a CM with records but no E-value lines wasn't read");
if (grep { /^EVSOURCE/ } read_lines($out)) { die "FAIL: subtest 5: a record for a set the CM doesn't carry was written\n"; }

fails("cmconvert --outfmt 1/a $part", "subtest 5", "only some search modes, which the INFERNAL1/a format can't store");

# 6. searches need the modes they use
run("cmsearch -Z 1 $part $seqs > $out", "subtest 6: local cmsearch with local-only E-values failed");
fails("cmsearch -Z 1 -g $part $seqs", "subtest 6", "CM \\S+ has no glocal CYK E-value parameters \\(ECM_N3ON_GC line\\)");
my $noli = tmp("noli.cm");
write_lines($noli, grep { ! /^ECM_N3ON_LI / } read_lines($full));
fails("cmsearch -Z 1 $noli $seqs", "subtest 6", "CM \\S+ has no local Inside E-value parameters \\(ECM_N3ON_LI line\\)");
run("cmsearch -Z 1 --cyk $noli $seqs > $out", "subtest 6: cmsearch --cyk without ECM_N3ON_LI failed");
fails("cmsearch -Z 1 $none $seqs", "subtest 6", "no E-value parameters were read for CM");
# --nonull3: the off-set of $part has LC only, so a local Inside search falls back to the on-set, with a note
run("cmsearch -Z 1 --nonull3 $part $seqs > $out", "subtest 6: --nonull3 cmsearch failed");
if (! grep { /^# WARNING: --nonull3, but CM \S+ has no --nonull3 E-value stats/ } read_lines($out)) { die "FAIL: subtest 6: no --nonull3 fallback note\n"; }
run("cmsearch -Z 1 --nonull3 $full $seqs > $out", "subtest 6: --nonull3 cmsearch with both sets failed");
if (grep { /^# WARNING: --nonull3/ } read_lines($out)) { die "FAIL: subtest 6: --nonull3 fell back with a full null3-off set\n"; }
# a CM with only the null3-off set (cmcalibrate --nonull3 alone): --nonull3 searches use it; default searches can't
my $offonly = tmp("offonly.cm");
write_lines($offonly, grep { ! /^(ECM_N3ON_|EVSOURCE ECM_N3ON )/ } read_lines($full));
run("cmsearch -Z 1 --nonull3 $offonly $seqs > $out", "subtest 6: --nonull3 cmsearch of a CM with only null3-off E-values failed");
if (grep { /^# WARNING: --nonull3/ } read_lines($out)) { die "FAIL: subtest 6: --nonull3 fell back for a CM with only a full null3-off set\n"; }
fails("cmsearch -Z 1 $offonly $seqs", "subtest 6", "no E-value parameters were read for CM");
my $scan = tmp("scan.cm");
`cp $part $scan`;
run("cmpress -F $scan > $out", "subtest 6: cmpress failed");
push @tmpfiles, map { "$scan.$_" } ("i1m", "i1i", "i1f", "i1p", "i1hf", "i1hp");
run("cmscan -Z 1 $scan $seqs > $out", "subtest 6: local cmscan with local-only E-values failed");
fails("cmscan -Z 1 -g $scan $seqs", "subtest 6", "CM \\S+ has no glocal CYK E-value parameters \\(ECM_N3ON_GC line\\)");
# ... and it fails before any query reaches the model's CM stages: the
# .i1f file records each model's E-value modes (cmscan checks them at
# model load), so a query with no hits fails too
my $nohit = tmp("nohit.fa");
write_lines($nohit, ">nohit\n" . ("ACGT" x 25) . "\n");
fails("cmscan -Z 1 -g $scan $nohit", "subtest 6", "CM \\S+ has no glocal CYK E-value parameters \\(ECM_N3ON_GC line\\)");
run("cmscan -Z 1 $scan $nohit > $out", "subtest 6: local cmscan of a no-hit query failed");
run("cmstat -E 1 $part > $out", "subtest 6: cmstat of a partial set failed");
if (! grep { /^\s+1\s+\S+\s+\S+\s+[-0-9.]+\s+[-0-9.]+\s+-\s+-\s+cm$/ } read_lines($out)) { die "FAIL: subtest 6: cmstat didn't print - for the missing modes\n"; }

foreach my $f (@tmpfiles) { unlink $f if -e $f; }
print "ok\n";
exit 0;

# run <cmd> (a program in $builddir/src, then its arguments); die with <msg> if it fails
sub run {
    my ($cmd, $msg) = @_;
    system("$builddir/src/$cmd 2> $tmppfx.err");
    if ($? != 0) { die "FAIL: $msg\n" . (-e "$tmppfx.err" ? slurp("$tmppfx.err") : ""); }
    unlink "$tmppfx.err";
}
# <cmd> must fail cleanly with stderr matching <re>
sub fails {
    my ($cmd, $subtest, $re) = @_;
    my $err = "$tmppfx.err";
    `$builddir/src/$cmd > /dev/null 2> $err`;
    my $rc = $?;
    my $msg = slurp($err); unlink $err;
    if ($rc == 0)         { die "FAIL: $subtest: '$cmd' didn't fail\n"; }
    if (($rc & 127) != 0) { die "FAIL: $subtest: '$cmd' crashed\n"; }
    if ($msg !~ /$re/)    { die "FAIL: $subtest: '$cmd' failed without the expected message /$re/:\n$msg"; }
}
# cmcalibrate <cmd> must be refused by the guard, naming <what> and the option(s) <opts>, leaving <cmfile> as it was
sub refusal_text { my ($cmd) = @_; `$builddir/src/$cmd > /dev/null 2> $tmppfx.err`; my $m = slurp("$tmppfx.err"); unlink "$tmppfx.err"; return $m; }
sub refused {
    my ($cmd, $cmfile, $subtest, $what, $opts) = @_;
    my $before = slurp($cmfile);
    fails($cmd, $subtest, "^\\nError: cmcalibrate would replace existing E-value parameters( for searches with null3 off)?; this requires an additional option\\.\\n");
    `$builddir/src/$cmd > /dev/null 2> $tmppfx.err`;
    my $msg = slurp("$tmppfx.err"); unlink "$tmppfx.err";
    if ($msg !~ /$what/)          { die "FAIL: $subtest: '$cmd' refusal doesn't say /$what/:\n$msg"; }
    if ($msg !~ /\Q$opts\E\./)    { die "FAIL: $subtest: '$cmd' refusal doesn't name $opts:\n$msg"; }
    if (slurp($cmfile) ne $before) { die "FAIL: $subtest: refused '$cmd' changed $cmfile\n"; }
}
sub stripped      { return join("", grep { ! /^(INFERNAL1|DATE|COM) / && ! /^INFERNAL1/ } read_lines($_[0])); }
sub stripped_conv { my $t = "$tmppfx.sc"; run("cmconvert -a $_[0] > $t", "cmconvert failed"); my $s = stripped($t); unlink $t; return $s; }
sub line_index    { my ($f, $re) = @_; my @l = read_lines($f); for (my $i = 0; $i < @l; $i++) { return $i if $l[$i] =~ /$re/; } return -1; }
sub read_lines    { my ($f) = @_; open(my $fh, "<", $f) || die "FAIL: couldn't open $f\n"; my @l = <$fh>; close $fh; return @l; }
sub slurp         { return join("", read_lines($_[0])); }
sub write_lines   { my ($f, @l) = @_; open(my $fh, ">", $f) || die "FAIL: couldn't write $f\n"; print $fh @l; close $fh; }
