/*

Copyright (c) 2026 Pierre Lindenbaum

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
The MIT License (MIT)
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

*/
/*

 Usage: ccnv predict [OPTIONS] {sample} {reference}                                                                                                    
                                                                                                                                                       
 Predict copy-number events for one sample.                                                                                                            
                                                                                                                                                       
╭─ Arguments ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╮
│ *    sample         <file>  BAM, CRAM, or sample Parquet input [required]                                                                           │
│ *    reference      <file>  Reference Parquet input [required]                                                                                      │
╰─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Options ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╮
│ --prefix              -o                   <path>                               Output path prefix for BED, VCF, and HTML deliverables              │
│ --sex                                      <autosomal|female|male>              Sex branch used for gonosome models [default: autosomal]            │
│ --penalty                                  <float>                              Breakpoint penalty multiplier (gamma) for calibrated mBIC           │
│                                                                                 segmentation                                                        │
│                                                                                 [default: 1.0]                                                      │
│ --z-threshold                              <float>                              Absolute segment z call cutoff [default: 3.0]                       │
│ --ratio-threshold                          <float>                              Absolute log2-ratio call cutoff; overrides z-score calling          │
│ --min-reference-bins                       <int range> [x>=1]                   Minimum within-sample reference bins [default: 3]                   │
│ --mask-repeats                             <int range> [x>=1]                   Within-sample masking iterations [default: 3]                       │
│ --max-blacklist-gap                        <int range> [x>=0]                   Maximum masked gap bridged during segmentation [default: 2000000]   │
│ --plot                    --no-plot        <bool>                               Write an interactive genome HTML plot [default: plot]               │
│ --cytobands                                <file>                               Cytoband BED/TSV file (.txt/.bed/.gz) to visualize above the plot   │
│                                                                                 (overrides bundled GRCh38 cytobands)                                │
│ --genes                                    <file>                               Gene track file (.bed/.tsv/.gtf/.gff/.gff3, plain or .gz/.bgz) to   │
│                                                                                 visualize in the HTML plot (overrides bundled GRCh38 clinical       │
│                                                                                 genes)                                                              │
│ --vcf                     --no-vcf         <bool>                               Write VCFv4.2 outputs for segments and calls (use --bins-vcf for    │
│                                                                                 per-bin VCF)                                                        │
│                                                                                 [default: vcf]                                                      │
│ --bins-vcf                --no-bins-vcf    <bool>                               Write bin-level VCFv4.2 output when --vcf is enabled                │
│                                                                                 [default: no-bins-vcf]                                              │
│ --threads             -t                   <int range> [x>=1]                   Worker threads for direct BAM/CRAM streaming and deliverable        │
│                                                                                 generation                                                          │
│                                                                                 [default: 96]                                                       │
│ --fasta                                    <file>                               Reference FASTA required for CRAM inputs                            │
│ --mappability                              <file>                               Mappability BigWig (.bw/.bigWig) track for covariate normalization  │
│                                                                                 (k-mer length should roughly match average sequencing read length)  │
│ --gc                                       <file>                               GC content track (.bw/.bigWig, .bed/.bed.gz, or .fa/.fasta/.fna)    │
│ --min-mappability                          <float range> [0.0<=x<=1.0]          Minimum bin mappability in [0, 1] required to stay unmasked         │
│                                                                                 [default: 0.5]                                                      │
│ --mode                                     <germline|prenatal>                  Analysis mode: germline constitutional CNV or prenatal NIPS cfDNA   │
│                                                                                 [default: germline]                                                 │
│ --twins                   --no-twins       <bool>                               Declare a known twin pregnancy in prenatal mode (--no-twins leaves  │
│                                                                                 automatic twin detection enabled)                                   │
│                                                                                 [default: no-twins]                                                 │
│ --loglevel                                 <debug|info|warning|error|critical>  Logging verbosity for pipeline steps [default: WARNING]             │
│ --help                -h                   <bool>                               Show this message and exit.                                         │
│ --version             -v                   <bool>                               Show version and exit                                               │
╰─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╯


bins.bed.gz:

>>> 8101
$1          #contig : chr1
$2            start : 40495000
$3              end : 40500000
$4               id : chr1:40495000-40500000
$5            ratio : -0.043572
$6           zscore : -0.497096
$7           weight : 122.005528
$8   reference_size : 747
$9           masked : false
$10          branch : autosomal
<<< 8101


*/


process CCNV_PREDICT {
tag "${meta.id}"
label 'process_single'
conda "${moduleDir}/../../../../conda/ccnv.yml"
input:
    tuple val(meta1), path(fasta)
    tuple val(meta2), path(fai)
    tuple val(meta3), path(cytobands)
    tuple val(meta4), path(gene_file)//bed/gtf/gff3
    tuple val(meta5), path(mappability)
    tuple val(meta6), path(ccnv_reference)
    tuple val(meta ), path(bam), path(bai)

output:
    tuple val(meta), path("*_qc.json"),emit:json
    tuple val(meta), path("*.html"),optional:true,emit:html
    tuple val(meta), path("*_bins.bed.gz"), path("*_bins.bed.gz.tbi"),emit:bins_bed
    tuple val(meta), path("*_bins.vcf.gz"), path("*_bins.vcf.gz.tbi"),optional:true,emit: bins_vcf
    tuple val(meta), path("*_segments.bed.gz"), path("*_segments.bed.gz.tbi"),emit:segments_bed
    tuple val(meta), path("*_calls.bed.gz"), path("*_calls.bed.gz.{tbi,csi}"),emit:calls_bed
    tuple val(meta), path("*_segments.vcf.gz"), path("*_segments.vcf.gz.tbi"),emit:segments_vcf
    tuple val(meta), path("*_calls.vcf.gz"), path("*_calls.vcf.gz.tbi"),optional:true,emit: calls_vcf
    path("versions.yml"),emit:versions
script:
    def args1 = task.ext.args1?:""
    def prefix = task.ext.prefix ?:"${meta.id}.ccnvpredict"
"""
ccnv predict\\
    --prefix "${prefix}" \\
    --threads ${task.cpus} \\
    ${cytobands?"--cytobands \"${cytobands}\"":""} \\
    ${fasta?"--fasta \"${fasta}\"":""} \\
    ${mappability?"--mappability \"${mappability}\"":""} \\
    ${gene_file?"--genes \"${gene_file}\"":""} \\
    ${args1} \\
    "${bam}" "${ccnv_reference}"


cat << '__EOF__' > versions.yml
${task.process}:
    ccnv: \$(ccnv --version 2>&1 )
__EOF__
"""

stub:
def prefix = task.ext.prefix ?:"${meta.id}.ccnvpredict"
"""
touch ${prefix}.html.yml ${prefix}.json \\
    ${prefix}_bins.bed.gz  ${prefix}_bins.bed.gz.tbi \\
    ${prefix}_bins.vcf.gz  ${prefix}_bins.vcf.gz.tbi \\
    ${prefix}_segments.bed.gz ${prefix}_segments.bed.gz.tbi \\
    ${prefix}_segments.vcf.gz ${prefix}_segments.vcf.gz.tbi \\
    ${prefix}_calls.bed.gz ${prefix}_calls.bed.gz.tbi

"""
}