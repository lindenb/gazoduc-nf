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
 Usage: ccnv reference [OPTIONS]                                                                                                                       
                                                                                                                                                       
 Build a reference model from control samples or a flat FASTA layout.                                                                                  
                                                                                                                                                       
╭─ Options ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╮
│ *  --prefix                                     <path>                               Output path prefix; writes PREFIX.ccnv [required]              │
│    --samplesheet          -s                    <file>                               Root-list samplesheet (.yaml, .yml, or .json) describing the   │
│                                                                                      cohort                                                         │
│    --fasta                                      <file>                               Reference FASTA for flat reference building                    │
│    --mode                                       <germline|prenatal>                  Analysis mode: germline constitutional CNV or prenatal NIPS    │
│                                                                                      cfDNA                                                          │
│                                                                                      [default: germline]                                            │
│    --prenatal-binsize                           <int range> [x>=1]                   Bin size in bases for prenatal models (default: 100000)        │
│                                                                                      [default: 100000]                                              │
│    --bin-size                                   <int range> [x>=1]                   Target bin size in bases [default: 5000]                       │
│    --all-contigs                                <bool>                               Include every FASTA contig in a flat reference                 │
│    --autosomal-contig                           <list[str]>                          Autosomal contig name; repeat as needed                        │
│    --sex-contig                                 <list[str]>                          Sex contig name; repeat as needed                              │
│    --sex-signal-contig                          <str>                                Contig used for inferred sex; higher fraction is male          │
│    --sex-cutoff                                 <float range> [0.0<=x<=1.0]          Signal-contig coverage fraction cutoff; samples above it are   │
│                                                                                      male                                                           │
│    --pca-components                             <int range> [x>=1]                   Maximum PCA components per branch (defaults to dynamic SVHT    │
│                                                                                      rank)                                                          │
│    --max-batch-memory-mb                        <int range> [x>=1]                   Maximum memory in MiB for distance batches [default: 256]      │
│    --min-cohort-size                            <int range> [x>=1]                   Minimum samples required for the autosomal branch              │
│                                                                                      [default: 10]                                                  │
│    --min-sex-group-size                         <int range> [x>=1]                   Minimum samples per sex for a sex-contig branch [default: 5]   │
│    --qc-report                --no-qc-report    <bool>                               Generate reference quality control report [default: qc-report] │
│    --mappability                                <file>                               Mappability BigWig (.bw/.bigWig) track for covariate           │
│                                                                                      normalization (k-mer length should roughly match average       │
│                                                                                      sequencing read length)                                        │
│    --gc                                         <file>                               GC content track (.bw/.bigWig, .bed/.bed.gz, or                │
│                                                                                      .fa/.fasta/.fna)                                               │
│    --min-mappability                            <float range> [0.0<=x<=1.0]          Minimum bin mappability in [0, 1] required to stay unmasked    │
│                                                                                      [default: 0.5]                                                 │
│    --threads              -t                    <int range> [x>=1]                   CPU budget for parallel loading and reference modeling         │
│                                                                                      [default: 96]                                                  │
│    --loglevel                                   <debug|info|warning|error|critical>  Logging verbosity for pipeline steps [default: WARNING]        │
│    --help                 -h                    <bool>                               Show this message and exit.                                    │
│    --version              -v                    <bool>                               Show version and exit                                          │
╰─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╯
*/


process CCNV_REFERENCE {
tag "${meta.id}"
label 'process_single'
conda "${moduleDir}/../../../../conda/ccnv.yml"
input:
    tuple val(meta1), path(fasta)
    tuple val(meta2), path(fai)
    tuple val(meta3), path(mappability)
    tuple val(meta4), path(gc_percent), path(gc_percent_idx)
    tuple val(meta ), path(samplesheet_yml),path(ccnv_files)

output:
    tuple val(meta), path("*.ccnv"), emit: ccnv
    tuple val(meta), path("*_qc.json"),optional: true,emit:json 
    path("versions.yml"),emit:versions
script:
    def args1 = task.ext.args1?:""
    def prefix = task.ext.prefix ?:"${meta.id}.ccnvref"
"""
ccnv reference\\
    --prefix "${prefix}" \\
    --threads ${task.cpus} \\
    ${gc_percent?"--gc \"${gc_percent}\"":""} \\
    ${mappability?"--mappability \"${mappability}\"":""} \\
    ${(!(samplesheet_yml) && fasta)?"--fasta \"${fasta}\"":""} \\
    ${args1} \\
    ${samplesheet_yml?"--samplesheet ${samplesheet_yml}":""}


cat << '__EOF__' > versions.yml
${task.process}:
    ccnv: \$(ccnv --version 2>&1 )
__EOF__
"""

stub:
    def prefix = task.ext.prefix ?:"${meta.id}.ccnvref"
"""
touch ${prefix}.ccnvversions.yml
"""
}