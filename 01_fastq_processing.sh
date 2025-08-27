#!/bin/bash

## SETTINGS USED

# 16S
# Chiar16SF–Chiar16SR
# Forward: TARTYCAACATCGRGGTC
# Reverse: CYGTRCDAAGGTAGCATA
# Min length: 175
# Max length: 300


# CO1 (Bombus)
# BombusF-BombusR
# Forward: AGWCAYCCTGGAATATGAA
# Reverse: GTGGRAAAGCTATATCAGG
# Min length: 100
# Max length: 140


# CO1 (Jusino)
# ANML: LCO1490--CO1‐CFMRa
# Forward: GGTCAACAAATCATAAAGATATTGG
# Reverse: GGWACTAATCAATTTCCAAATCC
# Min length: 100
# Max length: 190

### CHANGE THESE PARAMETERS IF NEEDED ###

# PRIMERS
# Use 5'-3' sequence; do NOT reverse-complement the reverse primer!
FPRIMER="GGTCAACAAATCATAAAGATATTGG"
RPRIMER="GGWACTAATCAATTTCCAAATCC"

### DON'T CHANGE ANYTHING BELOW THIS UNLESS YOU KNOW WHAT YOU ARE DOING! :-) ###

# SET STANDARD VARIABLES
# Number of threads available
NPROC=$(getconf _NPROCESSORS_ONLN 2>/dev/null || sysctl -n hw.ncpu)

# DEPENDENCY CHECK
echo -n "Checking dependencies... "
for name in fastp seqkit cutadapt rename fastqc multiqc
do
  [[ $(which $name 2>/dev/null) ]] || { 
    echo -en "\n$name cannot be found.";deps=1; 
    }
done
    [[ $deps -ne 1 ]] && echo "OK" || { 
        echo -en "\nPlease install or activate the above dependencies and rerun this script.\n";exit 1; 
}

# Make necessary directories
mkdir -p stats stats/raw stats/trimmed stats/clean clean trimmed results

# Remove extra junk in file names
for f in ./raw/*.fastq.gz; do
    # Strip off the .fastq.gz extension
    base="${f%.fastq.gz}"
    
    # Split the file name into an array using underscore as the delimiter
    IFS='_' read -ra parts <<< "$base"
    
    num_parts=${#parts[@]}

    if [ "$num_parts" -ge 3 ]; then
        first="${parts[0]}"
        second="${parts[1]}"
        second_last="${parts[$((num_parts - 2))]}"
        newname="${first}-${second}_${second_last}.fastq.gz"

        echo "Renaming: $f -> $newname"
        mv "$f" "$newname"
    else
        echo "Skipping: $f (unexpected format)"
    fi
done


# run fastqc to generate html reports of raw reads
fastqc -t $NPROC --svg --noextract -o ./stats/raw ./raw/*.fastq.gz
multiqc --interactive -n multiqc_report_raw_reads.html -o ./stats -i "Read quality before processing" ./stats/raw/.


# Deduplicate, error correct, and detect any remaining adapters with fastp (also output quality report)
### note: fastp doesn't recognize non-ACTG characters so primers must be removed after deduplication
for f in ./raw/*_R1.fastq.gz
    do

    base=$(basename ${f%%_*})    
    R1=${base}_R1
    R2=${base}_R2

    echo -en "\nProcessing sample $base ..."

    # cutadapt call to remove primers
    # -e 0 --no-indels: do not allow errors in adapters
    # --discard-untrimmed: remove sequences with no adapter matches
    # -m 100: discard reads shorter than 100 bp (gets rid of adapter contamination and small junk)
    # --max-n 0: remove reads with Ns (not allowed by DADA2)
    # --poly-a: remove polyA/T tails (sequencing artifacts) <-- note: requires newer version of cutadapt!
    # note: when json is supported by multiqc, `add --json=./stats/raw/$R1.cutadapt.json` to call and remove `> ./stats/raw/$R1.cutadapt.log`
    cutadapt -e 2.5 --no-indels -m 100 --max-n 0 --poly-a --cores=0 --discard-untrimmed -g $FPRIMER -G $RPRIMER -o ./trimmed/$R1.trimmed.fq.gz -p ./trimmed/$R2.trimmed.fq.gz ./raw/$R1.fastq.gz ./raw/$R2.fastq.gz > ./stats/raw/$R1.cutadapt.log

    # --detect_adapter_for_pe: trim remaining adapters 
    # --trim_poly_g: trim any poly G tails (cutadapt isn't good at this)
    # --disable_quality_filtering
    # --length_required 100
    fastp -i ./trimmed/$R1.trimmed.fq.gz -I ./trimmed/$R2.trimmed.fq.gz -o ./clean/$R1.clean.fq.gz -O ./clean/$R2.clean.fq.gz --detect_adapter_for_pe --trim_poly_g --trim_poly_x --disable_quality_filtering --length_required 100

	done

echo "Generating read statistics..."

# run fastqc to generate html reports of trimmed reads
fastqc -t $NPROC --svg --noextract -o ./stats/clean ./clean/*.clean.fq.gz

# compile stats from fastqc and cutadapt
multiqc --interactive -n multiqc_report_clean_reads.html -o ./stats -i "Read quality after processing" ./stats/clean/.

#seqkit stats -aT ./raw/*.fastq.gz > ./stats/raw.stats.tsv 
seqkit stats -aT ./clean/*.clean.fq.gz > ./stats/clean.stats.tsv

# cleanup


echo "Finished!"


