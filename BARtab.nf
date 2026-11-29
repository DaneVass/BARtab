/**
BARtab: A Nextflow pipeline to tabulate synthetic barcode counts from NGS data.

Author: Dane Vassiliadis, Henrietta Holze
Affiliation: Peter MacCallum Cancer Centre, Melbourne, Australia

**/

nextflow.enable.dsl = 2


//--------------------------------------------------------------------------------------
// Help message
//--------------------------------------------------------------------------------------

// https://www.coolgenerator.com/ascii-text-generator Delta Corps Priest 1

def logo() {
  return """
▀█████████▄     ▄████████    ▄████████     ███        ▄████████ ▀█████████▄  
  ███    ███   ███    ███   ███    ███ ▀█████████▄   ███    ███   ███    ███ 
  ███    ███   ███    ███   ███    ███    ▀███▀▀██   ███    ███   ███    ███ 
 ▄███▄▄▄██▀    ███    ███  ▄███▄▄▄▄██▀     ███   ▀   ███    ███  ▄███▄▄▄██▀  
▀▀███▀▀▀██▄  ▀███████████ ▀▀███▀▀▀▀▀       ███     ▀███████████ ▀▀███▀▀▀██▄  
  ███    ██▄   ███    ███ ▀███████████     ███       ███    ███   ███    ██▄ 
  ███    ███   ███    ███   ███    ███     ███       ███    ███   ███    ███ 
▄█████████▀    ███    █▀    ███    ███    ▄████▀     ███    █▀  ▄█████████▀  
                            ███    ███
"""
}

def helpMessage() {
  log.info logo() + """

---------------------- Tabulate Barcode Counts in NGS data ----------------------
                               Version = ${workflow.manifest.version}

  Usage: nextflow run danevass/bartab --indir <input dir>
                                      --outdir <output dir>
                                      --ref <path/to/reference/fasta>
                                      --mode <single-bulk | paired-bulk | single-cell>

    Input/output arguments:
      --indir                    Directory containing input *.fastq.gz files. 
                                    Must contain R1 and R2 if running in mode paired-bulk or single-cell.
                                    For single-cell mode, directory can contain BAM files.
      --input_type               Input file type, either fastq or bam, only relevant for single-cell mode [default = fastq]
      --ref                      Path to a reference fasta file for the barcode / sgRNA library.
                                    If null, reference-free workflow will be used for single-bulk and paired-bulk modes.
      --mode                     Workflow to run. <single-bulk, paired-bulk, single-cell>
      --outdir                   Output directory to place output [default = './']

    Read merging arguments:
      --mergeoverlap             Length of overlap required to merge paired-end reads [default = 10]

    Filtering arguments:
      --minqual                  Minimum PHRED quality per base [default = 20]
      --pctqual                  Percentage of bases within a read that must meet --minqual [default = 80]
      --complexity_threshold     Complexity filter [default = 0]
                                    Minimum percentage of bases that are different from their next base (base[i] != base[i+1])

    Trimming arguments:
      --constants                Which constant regions flanking barcode to search for in reads: up, down or both. 
                                 "all" runs all 3 modes and combines the results. <up, down, both, all> [default = 'up']
      --upconstant               Sequence of upstream constant region [default = 'CGATTGACTA'] // SPLINTR 1st gen upstream constant region
      --downconstant             Sequence of downstream constant region [default = 'TGCTAATGCG'] // SPLINTR 1st gen downstream constant region
      --up_coverage              Number of bases of the upstream constant that must be covered by the sequence [default = 3]
      --down_coverage            Number of bases of the downstream constant that must be covered by the sequence [default = 3]
      --constantmismatches       Proportion of mismatched bases allowed in constant regions [default = 0.1]
      --min_readlength           Minimum length of barcode sequence [default = 20]
      --barcode_length           Optional. Length of barcode if it is the same for all barcodes. 
                                    If constant regions are trimmed on both ends, reads are filtered for this length. 
                                    If either constant region is trimmed, this is the maximum sequence length. 
                                    If barcode_length is set, alignments to the middle of a barcode sequence are filtered out.
      --trim_length              Trim barcode reads to min_readlength before mapping. Only with constants up or down [default = false]

    Mapping arguments:
      --alnmismatches            Number of allowed mismatches during reference mapping [default = 2]
      --barcode_length           (see trimming arguments)
      --cluster_unmapped         Cluster unmapped reads with starcode [default = false]

    Reference-free arguments:
      --cluster_distance         Defines the Levenshtein distance for clustering lineage barcodes [default = 3].
      --cluster_ratio            Cluster ratio for message passing clustering. 
                                    A cluster of barcode sequences can absorb a smaller one only if it is at least x times bigger [default = 3].

    Single-cell arguments:
      --cb_umi_pattern           Cell barcode and UMI pattern on read 1, required for fastq input. 
                                    N = UMI position, C = cell barcode position [default = CCCCCCCCCCCCCCCCNNNNNNNNNNNN]
      --cellnumber               Number of cells expected in sample, only required when fastq provided. whitelist_indir and cellnumber are mutually exclusive
      --whitelist_indir          Directory that contains a cell ID whitelist for each sample <sample_id>_whitelist.tsv
      --umi_dist                 Hamming distance between UMIs to be collapsed during counting [default = 1]
      --umi_count_filter         Minimum number of UMIs per barcode per cell [default = 1]
      --umi_fraction_filter      Minimum fraction of UMIs per barcode per cell compared to dominant barcode in cell 
                                    (barcode supported by most UMIs) [default = 0.3]
      --pipeline                 Pipeline that generated the single-cell input <cellranger, starsolo, splitpipe, saw> [default = cellranger]
                                    cellranger, starsolo: BAM from Cell Ranger or STARsolo, or amplicon fastq files
                                    splitpipe: BAM from Parse Biosciences split-pipe
                                    saw: fastq files from the Stereo-seq SAW pipeline

    Resources:
      --max_cpus                 Maximum number of CPUs [default = 6]
      --max_memory               Maximum memory [default = "14.GB"]
      --max_time                 Maximum time [default = "40.h"]

    Optional arguments:
      -profile                   Configuration profile to use. Can use multiple (comma separated)
                                    Available: conda, docker, singularity, apptainer, slurm, lsf
      --email                    Direct output messages to this address [default = '']
      --help                     Print this help statement.

    Author:
      Dane Vassiliadis (dane.vassiliadis@petermac.org)
      Henrietta Holze (henrietta.holze@petermac.org)
    """
}

//--------------------------------------------------------------------------------------
// Preflight checks
//--------------------------------------------------------------------------------------

def validateParams() {
  if (!params.mode) {
    error "Error: please set parameter --mode <single-bulk,paired-bulk,single-cell>."
  }
  if (!["single-bulk", "paired-bulk", "single-cell"].contains(params.mode)) {
    error "Error: please set parameter --mode <single-bulk,paired-bulk,single-cell>."
  }
  if (params.input_type != "fastq" && params.input_type != "bam") {
    error "Error: please choose a valid value for --input_type <fastq,bam>."
  }
  if (params.mode != "single-cell" && params.input_type == "bam") {
    error "Error: bulk workflows do not accept BAM file input."
  }
  if (!params.indir) {
    error "Error: please provide the location of input files via the parameter indir."
  }
  if (!params.outdir) {
    error "Error: please specify location of output directory via parameter outdir."
  }
  if (!["up", "down", "both", "all"].contains(params.constants)) {
    error "Error: unsupported value for parameter constants. Choose either up, down, both or all (default up)."
  }
  if (params.constants == "both" && params.barcode_length && params.min_readlength) {
    log.warn "min_readlength=${params.min_readlength} will be ignored because barcode_length=${params.barcode_length} and constants=${params.constants}. Reads will be filtered to match the exact barcode length."
  }
  if (params.mode == "single-cell" && params.input_type == "fastq" && params.pipeline != "saw" && !params.whitelist_indir && !params.cellnumber) {
    error "Error: Please provide either a whitelist or the expected number of cells for cell ID and UMI extraction."
  }
  if (params.mode == "single-cell" && !["cellranger", "starsolo", "splitpipe", "saw"].contains(params.pipeline)) {
    error "Error: unsupported value for parameter pipeline. Choose either cellranger, starsolo, splitpipe or saw (default cellranger)."
  }
  if (params.mode == "single-cell" && params.pipeline == "splitpipe" && params.input_type != "bam") {
    error "Error: pipeline=splitpipe requires input_type=bam."
  }
  if (params.mode == "single-cell" && params.pipeline == "saw" && params.input_type != "fastq") {
    error "Error: pipeline=saw requires input_type=fastq."
  }
  // clustering with starcode-umi requires cell barcode and UMI in the read name as added by umi_tools extract.
  // reads from BAM input only get them after mapping and SAW reads use a different read name format.
  if (params.mode == "single-cell" && (params.input_type == "bam" || params.pipeline == "saw") && (!params.ref || params.cluster_unmapped)) {
    error "Error: reference-free mode and cluster_unmapped are only supported for single-cell fastq input from 10X-style amplicon sequencing. Please provide a reference and set cluster_unmapped=false."
  }
}

//--------------------------------------------------------------------------------------
// Run info
//--------------------------------------------------------------------------------------

def logParams() {
  // collect lines and log them at once so they are printed as one block
  def lines = []
  lines << logo()
  lines << " ---------------------- Tabulate Barcode Counts in NGS ----------------------"
  lines << "                               Version = ${workflow.manifest.version} "
  lines << ""
  lines << "      Run parameters: "
  lines << " ========================"
  lines << " Mode                     : ${params.mode}"
  lines << " Input directory          : ${params.indir}"
  lines << " Input type               : ${params.input_type}"
  if (params.whitelist_indir) {
    lines << " Whitelist directory      : ${params.whitelist_indir}"
  }
  lines << " Output directory         : ${params.outdir}"
  if (params.ref) {
    lines << " Reference fasta          : ${params.ref}"
    lines << " Cluster unmapped         : ${params.cluster_unmapped}"
  }
  if (params.mode == "paired-bulk") {
    lines << " Merge overlap            : ${params.mergeoverlap}"
  }
  if (params.mode != "single-cell" || (params.input_type == "fastq" && params.pipeline != "saw")) {
    lines << " Minimum PHRED quality    : ${params.minqual}"
    lines << " Quality percentage       : ${params.pctqual}%"
    lines << " Complexity threshold     : ${params.complexity_threshold}%"
  }
  lines << " Upstream constant        : ${params.upconstant}"
  lines << " Downstream constant      : ${params.downconstant}"
  lines << " Upstream coverage        : ${params.up_coverage}"
  lines << " Downstream coverage      : ${params.down_coverage}"
  lines << " Constants to use         : ${params.constants}"
  lines << " Constant mismatches      : ${params.constantmismatches}"
  lines << " Min. barcode read length : ${params.min_readlength}"
  if (params.barcode_length) {
    lines << " Barcode length           : ${params.barcode_length}"
  }
  if (params.ref || params.cluster_unmapped) {
    lines << " Alignment mismatches     : ${params.alnmismatches}"
  } else {
    lines << " Cluster distance         : ${params.cluster_distance}"
    lines << " Cluster ratio            : ${params.cluster_ratio}"
  }
  if (params.mode == "single-cell" && params.pipeline != "saw") {
    lines << " UMI distance             : ${params.umi_dist}"
    lines << " UMI count filter         : ${params.umi_count_filter}"
    lines << " UMI fraction filter      : ${params.umi_fraction_filter}"
  }
  if (params.mode == "single-cell" && params.input_type == "fastq" && params.pipeline != "saw") {
    lines << " Cell barcode UMI pattern : ${params.cb_umi_pattern}"
  }
  if (params.mode == "single-cell" && params.input_type == "fastq" && !params.whitelist_indir && params.pipeline != "saw") {
    lines << " Cell number              : ${params.cellnumber}"
  }
  lines << " Email                    : ${params.email}"
  lines << " ========================"
  lines << ""

  log.info lines.join("\n")
}


//--------------------------------------------------------------------------------------
// Completion
//--------------------------------------------------------------------------------------

// Print completion messages and send mail notification
def onCompletion() {
  def RED   = '\033[0;31m'
  def GREEN = '\033[0;32m'
  def NC    = '\033[0m'

  def status = workflow.success ? "${GREEN}SUCCESS${NC}" : "${RED}ERROR${NC}"
  log.info """
 ---------------------- BARtab Pipeline has finished ----------------------

Status:   ${status}
Pipeline completed at: ${workflow.complete}
Pipeline runtime: ${workflow.duration}
"""

  if (params.email) {
    def msg = """\
        Pipeline execution summary
        ---------------------------
        Completed at: ${workflow.complete}
        Duration    : ${workflow.duration}
        Success     : ${workflow.success}
        workDir     : ${workflow.workDir}
        exit status : ${workflow.exitStatus}
        Error report: ${workflow.errorReport ?: '-'}
        """
        .stripIndent()

    def mail = [to: params.email, subject: "BARtab execution report", body: msg]
    // MultiQC report does not exist if the pipeline failed before it ran
    def report = file("${params.outdir}/reports/multiqc/multiqc_report.html")
    if (report.exists()) {
      mail.attach = report
    }

    log.info "Sending runtime report to ${params.email}\n"
    sendMail(mail)
  }
}

//--------------------------------------------------------------------------------------
// Named workflow for pipeline
//--------------------------------------------------------------------------------------

include { SINGLE_CELL } from './workflows/single_cell'
include { BULK } from './workflows/bulk'

workflow {
  if (params.help) {
    helpMessage()
    exit 0
  }

  validateParams()
  logParams()

  // in a function because `workflow` is not accessible inside the onComplete closure with strict syntax
  workflow.onComplete {
    onCompletion()
  }

  if (params.mode == "single-bulk") {

    println "Running single-end bulk workflow"
    println ""

    BULK ()
  }
  else if (params.mode == "paired-bulk") {
    
    println "Running paired-end bulk workflow"
    println ""

    BULK ()
  }
  else if (params.mode == "single-cell") {
    println "Running single-cell workflow"
    println ""

    SINGLE_CELL ()
  }
}
