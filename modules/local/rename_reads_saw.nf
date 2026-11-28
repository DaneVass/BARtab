process RENAME_READS_SAW {
    tag "$sample_id"
    label "process_high_sc"

    // modify read name to keep MID in header
    // @DP8400029380TLL1C001R00701707112|Cx:i:37103|Cy:i:80544 57F58031B1F9 7B77C
    // to 
    // @DP8400029380TLL1C001R00701707112|37103_80544|7B77C

    input:
        // fastq with unmapped reads from SAW pipeline
        tuple val(sample_id), path(reads)

    output:
        tuple val(sample_id), path("${sample_id}_renamed.fastq.gz")

    script:
        // -k keeps chunks in input order. Chunks are split at arbitrary lines, so reordering them breaks fastq records
        // [^ ]* instead of \w for compatibility with BSD sed (macOS)
        """
        gunzip -c ${reads} | parallel -k -j ${task.cpus} --pipe 'sed "s/Cx:i://g;s/|Cy:i:/_/g;s/ [^ ]* /|/g"' | gzip > ${sample_id}_renamed.fastq.gz
        """
}
