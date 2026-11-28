process MULTIQC {
    label "process_single"

    input:
        path multiqc_config
        // QC files of all processes. MULTIQC waits until all of them are created.
        // stage each file in its own directory to avoid file name collisions
        path multiqc_files, stageAs: "?/*"

    output:
        path "multiqc_report.html"
        path "multiqc_data"

    script:
        """
        multiqc --config ${multiqc_config} -f .
        """
}
