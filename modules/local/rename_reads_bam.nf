// add cell barcode and UMI to read name
// necessary for BAM from cellranger or STARsolo as input
// performed at this point only on aligned sequences because the process is very slow on large files
process RENAME_READS_BAM {
    label "process_high_sc"
    tag "$sample_id"

    input:
        // sam containing mapped reads, bam from cellranger
        tuple val(sample_id), path(sam), path(bam)

    output:
        tuple val(sample_id), path("${sample_id}.mapped_renamed.sam")

    script:
        """
        # Save the header lines
        samtools view -H $sam > SAM_header.sam

        # get lines from input bam (containing cb and umi info) that are mapped to ref
        # create header that contains cb and umi, needed for umi_tools count
        # first column is original header to merge on later
        # CB and UB tags are found in any order. Cell Ranger's -1 suffix is removed, STARsolo barcodes have none
        awk -F"\t" -v OFS="\t" '
            FNR==NR {lines[\$1]; next}
            \$1 in lines {
                cb = ""; ub = ""
                for (i = 12; i <= NF; i++) {
                    if (\$i ~ /^CB:Z:/) cb = substr(\$i, 6)
                    else if (\$i ~ /^UB:Z:/) ub = substr(\$i, 6)
                }
                sub(/-1\$/, "", cb)
                print \$1, \$1 "_" cb "_" ub
            }' <(samtools view $sam | cut -f1) <(samtools view -f 4 -d CB $bam) |\
        sort -S 2G -k1,1 > read_names.txt

        # join based on first column, then print all but first column
        join -j1 -t "\$(echo -e "\t")" read_names.txt <(samtools view $sam | sort -S 2G -k1,1) |\\
        awk -v OFS="\t" '{\$1=""; print substr(\$0,2)}' > SAM_body_renamed.sam

        # Combine header and body, compress
        cat SAM_header.sam SAM_body_renamed.sam > ${sample_id}.mapped_renamed.sam

        rm SAM_header.sam read_names.txt SAM_body_renamed.sam
        """
}
