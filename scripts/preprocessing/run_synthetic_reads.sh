#!/bin/bash -l
# Step 8 task: generate the synthetic reads (GC SYNTH_GC). Submitted by make_synthetic_reads.sh only.
#  1. compile UNCC's generator and validator (java/org/daisy/) into a fresh folder
#  2. regenerate UNCC's pilot (SYNTH_PILOT_PAIRS, UNCC's GC 0.458 / scale 10.7) and require its published SHA-256s,
#     which proves this Java build produces exactly UNCC's reads
#  3. generate SYNTH_PAIRS pairs at SYNTH_GC / SYNTH_LENGTH_SCALE and validate them (pairing, bases,
#     GC within 0.002 of SYNTH_GC, mean length within 1 bp of the model's)
#  4. publish them as SYNTH_READS_DIR/<SYNTH_NAME>.synthetic_{1,2}.fastq.gz
: "${CMDNA_CONFIG:?run_synthetic_reads.sh is submitted by make_synthetic_reads.sh, not directly}"
source "$(dirname "$CMDNA_CONFIG")/../scripts/preprocessing/lib.sh"
START=$(date +%s)
cmdna_task_sample

cmdna_conda && cmdna_activate "$JAVA_ENV" || exit 1
JAVA="$JAVA_HOME/bin/java"; JAVAC="$JAVA_HOME/bin/javac"
echo "$("$JAVA" -version 2>&1 | head -1)  ($JAVA)"
SRC="${CMDNA_ROOT}/scripts/preprocessing/java"
for f in RandomReadGenerator FastqValidator; do
	echo "${f}.java sha256 $(sha256sum "${SRC}/org/daisy/${f}.java" | cut -d' ' -f1)"
done

out="$SYNTH_READS_DIR"
work="${out}/.work_${SLURM_ARRAY_JOB_ID}"
rm -rf "$work"; mkdir -p "$work/classes"
trap 'rm -rf "$work"' EXIT
JOPTS=(-Xmx4g -Djava.io.tmpdir="$work")

"$JAVAC" -encoding UTF-8 -d "$work/classes" "${SRC}/org/daisy/RandomReadGenerator.java" "${SRC}/org/daisy/FastqValidator.java" \
	|| { echo "Error: javac failed"; exit 1; }

# 2. pilot check
"$JAVA" "${JOPTS[@]}" -cp "$work/classes" org.daisy.RandomReadGenerator "$SYNTH_PILOT_PAIRS" \
	"$SYNTH_SEED_R1" "$SYNTH_SEED_R2" "$work/pilot_1.fastq.gz" "$work/pilot_2.fastq.gz" || { echo "Error: pilot generation failed"; exit 1; }
p1=$(sha256sum "$work/pilot_1.fastq.gz" | cut -d' ' -f1); p2=$(sha256sum "$work/pilot_2.fastq.gz" | cut -d' ' -f1)
echo "Pilot R1 sha256 $p1 (expected $SYNTH_PILOT_SHA256_R1)"
echo "Pilot R2 sha256 $p2 (expected $SYNTH_PILOT_SHA256_R2)"
if [ "$p1" != "$SYNTH_PILOT_SHA256_R1" ] || [ "$p2" != "$SYNTH_PILOT_SHA256_R2" ]; then
	echo "Error: pilot reads differ from UNCC's; this Java build would not reproduce their reads. Nothing generated."
	exit 1
fi
echo "Pilot matches UNCC's July 2026 run."

# 3. full run, then validate
echo "Full run: GC $SYNTH_GC, length scale $SYNTH_LENGTH_SCALE"
"$JAVA" "${JOPTS[@]}" -cp "$work/classes" org.daisy.RandomReadGenerator "$SYNTH_PAIRS" \
	"$SYNTH_SEED_R1" "$SYNTH_SEED_R2" "$work/full_1.fastq.gz" "$work/full_2.fastq.gz" "$SYNTH_GC" "$SYNTH_LENGTH_SCALE" \
	|| { echo "Error: generation failed"; exit 1; }
"$JAVA" "${JOPTS[@]}" -cp "$work/classes" org.daisy.FastqValidator "$SYNTH_PAIRS" \
	"$work/full_1.fastq.gz" "$work/full_2.fastq.gz" "$SYNTH_GC" "$SYNTH_LENGTH_SCALE" | tee "$work/validation.txt"
[ "${PIPESTATUS[0]}" -eq 0 ] && grep -q "validation PASS" "$work/validation.txt" || { echo "Error: validation failed"; exit 1; }

# 4. publish (both mates, or neither)
for m in 1 2; do
	mv -f "$work/full_${m}.fastq.gz" "${out}/${sample}.synthetic_${m}.fastq.gz" || { echo "Error: could not write ${out}"; exit 1; }
done
mv -f "$work/validation.txt" "${out}/${sample}.validation.txt"
(cd "$out" && sha256sum "${sample}.synthetic_1.fastq.gz" "${sample}.synthetic_2.fastq.gz" > "${sample}.sha256")
cat "${out}/${sample}.sha256"
echo "Done: $sample in $(cmdna_elapsed "$START")"
echo "Beam me up, Scotty!"
