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

 Usage: ccnv extract [OPTIONS] {alignment}                                                                                                             
                                                                                                                                                       
 Extract binned counts from one alignment into canonical sample Parquet.                                                                               
                                                                                                                                                       
╭─ Arguments ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╮
│ *    alignment      <file>  BAM or CRAM input; single-threaded extraction streams without an index, while --threads > 1 requires a .bai, .csi, or   │
│                             .crai index                                                                                                             │
│                             [required]                                                                                                              │
╰─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Options ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╮
│ --prefix                        <path>                               Output path prefix; writes PREFIX.ccnv                                         │
│ --bin-size                      <int range> [x>=1]                   Target bin size in bases [default: 5000]                                       │
│ --fasta                         <file>                               Reference FASTA required for CRAM inputs                                       │
│ --min-mapq                      <int range> [x>=0]                   Minimum mapping quality to keep [default: 1]                                   │
│ --keep-duplicates               <bool>                               Keep SAM duplicate reads                                                       │
│ --keep-secondary                <bool>                               Keep secondary alignments                                                      │
│ --keep-supplementary            <bool>                               Keep supplementary alignments                                                  │
│ --allow-improper-pairs          <bool>                               Keep paired reads that are not proper pairs                                    │
│ --all-contigs                   <bool>                               Bin every header contig instead of canonical chromosomes only                  │
│ --threads               -t      <int range> [x>=1]                   CPU budget for parallel 50 Mb tile streaming and BAM/CRAM decompression        │
│                                                                      (requires alignment index when > 1)                                            │
│                                                                      [default: 96]                                                                  │
│ --loglevel                      <debug|info|warning|error|critical>  Logging verbosity for pipeline steps [default: WARNING]                        │
│ --help                  -h      <bool>                               Show this message and exit.                                                    │
│ --version               -v      <bool>                               Show version and exit                                                          │
╰─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╯
*/


process CCNV_EXTRACT {
tag "${meta.id}"
label 'process_single'
conda "${moduleDir}/../../../../conda/ccnv.yml"
input:
    tuple val(meta1), path(fasta)
    tuple val(meta2), path(fai)
    tuple val(meta ), path(bam), path(bai)

output:
    tuple val(meta), path("*.ccnv"), emit: ccnv /* apache parquet */
    path("versions.yml"),emit:versions
script:
    def args1 = task.ext.args1?:""
    def prefix = task.ext.prefix ?:"${meta.id}.ccnvextract"
"""
ccnv extract\\
    --prefix "${prefix}" \\
    --threads ${task.cpus} \\
    ${fasta?"--fasta \"${fasta}\"":""} \\
    ${args1} \\
    "${bam}"


cat << '__EOF__' > versions.yml
${task.process}:
    ccnv: \$(ccnv --version 2>&1 )
__EOF__
"""

stub:
def prefix = task.ext.prefix ?:"${meta.id}.ccnvextract"
"""
touch ${prefix}.ccnvversions.yml
"""
}