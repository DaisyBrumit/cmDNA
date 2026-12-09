#!/bin/bash
# Tests for the step 8 generator (scripts/preprocessing/java/org/daisy/):
#  - UNCC's GeneratorTest (deterministic, valid FASTQ, independent mates)
#  - the 100,000-pair pilot matches UNCC's published SHA-256s (config/pipeline.conf.sh), with the
#    defaults and with GC 0.458 / scale 10.7 given explicitly
#  - reads at the config's SYNTH_GC / SYNTH_LENGTH_SCALE pass the validator for those settings
# Needs Java 17:   conda activate cmdna-java-17 && bash scripts/tests/test_synthetic_reads.sh
# Exit status 0 = all checks passed.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/../../config/pipeline.conf.sh" || exit 1
JAVA="${JAVA_HOME:+$JAVA_HOME/bin/}java"; JAVAC="${JAVA_HOME:+$JAVA_HOME/bin/}javac"
sha() { if command -v sha256sum >/dev/null; then sha256sum "$1"; else shasum -a 256 "$1"; fi | cut -d' ' -f1; }
fail=0
check() { if [ "$1" = 0 ]; then echo "  ok    $2"; else echo "  FAIL  $2"; fail=$((fail+1)); fi; }

t=$(mktemp -d); trap 'rm -rf "$t"' EXIT
echo "Java: $("$JAVA" -version 2>&1 | head -1)"
"$JAVAC" -encoding UTF-8 -d "$t/classes" "$HERE/../preprocessing/java/org/daisy/"*.java "$HERE/java/org/daisy/GeneratorTest.java"
check $? "compiles"
TMPDIR="$t" "$JAVA" -ea -cp "$t/classes" org.daisy.GeneratorTest > "$t/gt.txt" 2>&1; grep -q "GeneratorTest PASS" "$t/gt.txt"
check $? "GeneratorTest: same seeds give the same reads, mates differ, FASTQ valid"
"$JAVA" -cp "$t/classes" org.daisy.RandomReadGenerator "$SYNTH_PILOT_PAIRS" "$SYNTH_SEED_R1" "$SYNTH_SEED_R2" \
	"$t/p1.fq.gz" "$t/p2.fq.gz" >/dev/null
[ "$(sha "$t/p1.fq.gz")" = "$SYNTH_PILOT_SHA256_R1" ] && [ "$(sha "$t/p2.fq.gz")" = "$SYNTH_PILOT_SHA256_R2" ]
check $? "pilot ($SYNTH_PILOT_PAIRS pairs) is byte-identical to UNCC's"
"$JAVA" -cp "$t/classes" org.daisy.FastqValidator "$SYNTH_PILOT_PAIRS" "$t/p1.fq.gz" "$t/p2.fq.gz" > "$t/v.txt" 2>&1
grep -q "validation PASS" "$t/v.txt"; check $? "pilot passes FastqValidator ($(head -1 "$t/v.txt"))"
"$JAVA" -cp "$t/classes" org.daisy.RandomReadGenerator "$SYNTH_PILOT_PAIRS" "$SYNTH_SEED_R1" "$SYNTH_SEED_R2" \
	"$t/e1.fq.gz" "$t/e2.fq.gz" 0.458 10.7 >/dev/null
[ "$(sha "$t/e1.fq.gz")" = "$SYNTH_PILOT_SHA256_R1" ] && [ "$(sha "$t/e2.fq.gz")" = "$SYNTH_PILOT_SHA256_R2" ]
check $? "explicit GC 0.458 / scale 10.7 gives the same bytes as UNCC's pilot"
"$JAVA" -cp "$t/classes" org.daisy.RandomReadGenerator "$SYNTH_PILOT_PAIRS" "$SYNTH_SEED_R1" "$SYNTH_SEED_R2" \
	"$t/c1.fq.gz" "$t/c2.fq.gz" "$SYNTH_GC" "$SYNTH_LENGTH_SCALE" >/dev/null
"$JAVA" -cp "$t/classes" org.daisy.FastqValidator "$SYNTH_PILOT_PAIRS" "$t/c1.fq.gz" "$t/c2.fq.gz" \
	"$SYNTH_GC" "$SYNTH_LENGTH_SCALE" > "$t/c.txt" 2>&1
grep -q "validation PASS" "$t/c.txt"; check $? "config settings (GC $SYNTH_GC, scale $SYNTH_LENGTH_SCALE) pass FastqValidator ($(head -1 "$t/c.txt"))"
"$JAVA" -cp "$t/classes" org.daisy.FastqValidator "$SYNTH_PILOT_PAIRS" "$t/c1.fq.gz" "$t/c2.fq.gz" 0.458 10.7 > /dev/null 2>&1
[ $? -ne 0 ]; check $? "FastqValidator rejects them against GC 0.458 / scale 10.7"

echo; [ "$fail" = 0 ] && echo "All checks passed" || echo "$fail check(s) FAILED"
[ "$fail" = 0 ]
