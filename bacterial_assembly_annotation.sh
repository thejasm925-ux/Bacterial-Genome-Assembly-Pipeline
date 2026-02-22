#!/bin/bash

set -e  # Exit on error

# ====== Directories ======
RAW_DIR="raw_data"
TRIMMED_DIR="trimmed_data"
FASTQC_DIR="fastqc_results"
SPADES_DIR="spades_output"
QUAST_DIR="quast_output"
PROKKA_DIR="prokka_output"

mkdir -p $RAW_DIR $TRIMMED_DIR $FASTQC_DIR $SPADES_DIR $QUAST_DIR $PROKKA_DIR

# ====== Load conda if needed ======
source ~/miniconda3/etc/profile.d/conda.sh

# ====== Tool Check ======
for tool in prefetch fastq-dump fastp fastqc spades.py; do
  if ! command -v $tool &> /dev/null; then
    echo "❌ Error: '$tool' not found in PATH."
    exit 1
  fi
done

# ====== Check input file ======
if [ ! -f "srr_list.txt" ]; then
  echo "❌ File 'srr_list.txt' not found. Please create it with one SRR ID per line."
  exit 1
fi

# ====== Main Loop ======
while read -r SRR_ID; do
  echo "==============================="
  echo "🔄 Processing $SRR_ID"
  echo "==============================="

  # Step 1: Download SRA (skip if already exists)
  SRA_PATH=$(find $RAW_DIR ~/ncbi/public/sra -name "${SRR_ID}.sra" | head -n 1)

  if [ ! -f "$SRA_PATH" ]; then
    echo "📥 Downloading $SRR_ID.sra..."
    for attempt in {1..3}; do
      prefetch $SRR_ID --output-directory $RAW_DIR && break
      echo "Attempt $attempt failed. Retrying in 5s..."
      sleep 5
    done

    SRA_PATH=$(find $RAW_DIR ~/ncbi/public/sra -name "${SRR_ID}.sra" | head -n 1)
    if [ ! -f "$SRA_PATH" ]; then
      echo "❌ Failed to download $SRR_ID.sra"
      continue
    fi
  else
    echo "✅ Found existing SRA file: $SRA_PATH"
  fi

  # Step 2: Convert to FASTQ
  echo "📦 Converting $SRR_ID.sra to FASTQ"
  fastq-dump --split-files "$SRA_PATH" -O $RAW_DIR

  # Step 3: Trimming and QC with fastp
  echo "🧹 Trimming and filtering reads with fastp"
  fastp \
    -i $RAW_DIR/${SRR_ID}_1.fastq \
    -I $RAW_DIR/${SRR_ID}_2.fastq \
    -o $TRIMMED_DIR/${SRR_ID}_1_paired.fastq \
    -O $TRIMMED_DIR/${SRR_ID}_2_paired.fastq \
    --thread 4 \
    --detect_adapter_for_pe \
    --html $FASTQC_DIR/${SRR_ID}_fastp.html \
    --json $FASTQC_DIR/${SRR_ID}_fastp.json

  # Step 4: Post-trim QC (optional)
  echo "🔍 Running FastQC on trimmed reads"
  fastqc \
    $TRIMMED_DIR/${SRR_ID}_1_paired.fastq \
    $TRIMMED_DIR/${SRR_ID}_2_paired.fastq \
    -o $FASTQC_DIR

  # Step 5: Assembly with SPAdes
  echo "🧬 Assembling reads with SPAdes"
  if [ ! -s $TRIMMED_DIR/${SRR_ID}_1_paired.fastq ] || [ ! -s $TRIMMED_DIR/${SRR_ID}_2_paired.fastq ]; then
    echo "❌ Skipping SPAdes for $SRR_ID: trimmed files are empty."
    continue
  fi

  spades.py \
    -1 $TRIMMED_DIR/${SRR_ID}_1_paired.fastq \
    -2 $TRIMMED_DIR/${SRR_ID}_2_paired.fastq \
    -o $SPADES_DIR/$SRR_ID

  # Step 6: Assembly QC with QUAST
  echo "📊 Assessing assembly with QUAST"
  conda activate quast-env
  ASSEMBLY="$SPADES_DIR/$SRR_ID/scaffolds.fasta"
  if [ -f "$ASSEMBLY" ]; then
    quast $ASSEMBLY -o $QUAST_DIR/$SRR_ID
  else
    echo "⚠️ SPAdes failed to produce scaffolds.fasta. Skipping QUAST and Prokka."
    continue
  fi

  # Step 7: Annotation with Prokka
  echo "🔎 Annotating assembly with Prokka"
  conda activate prokka-env
  prokka $ASSEMBLY \
    --outdir $PROKKA_DIR/$SRR_ID \
    --prefix ${SRR_ID}_annotation \
    --genus Escherichia --species coli --strain K12

  echo "✅ Completed $SRR_ID"

done < srr_list.txt

