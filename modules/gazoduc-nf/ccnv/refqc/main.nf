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
                                                                                                                                                       
 Usage: ccnv ref-qc [OPTIONS] {reference}                                                                                                              
                                                                                                                                                       
 Analyze an existing reference model and evaluate quality control metrics.                                                                             
                                                                                                                                                       
╭─ Arguments ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╮
│ *    reference      <file>  Reference Parquet file (.ccnv) [required]                                                                               │
╰─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╯
╭─ Options ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╮
│ --prefix            <path>                               Prefix for report output; writes PREFIX_qc.json (defaults to reference path without        │
│                                                          suffix)                                                                                    │
│ --loglevel          <debug|info|warning|error|critical>  Logging verbosity for pipeline steps [default: WARNING]                                    │
│ --help      -h      <bool>                               Show this message and exit.                                                                │
│ --version   -v      <bool>                               Show version and exit                                                                      │
╰─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────╯
*/


process CCNV_REF_QC {
tag "${meta.id}"
label 'process_single'
conda "${moduleDir}/../../../../conda/ccnv.yml"
input:
    tuple val(meta ), path(ccnv)
output:
    tuple val(meta), path("*_qc.json"),emit:json 
    path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix ?:"${meta.id}.ccnvrefqc"
"""
ccnv ref-qc\\
    --prefix "${prefix}" \\
    ${ccnv}


cat << '__EOF__' > versions.yml
${task.process}:
    ccnv: \$(ccnv --version 2>&1 )
__EOF__
"""

stub:
    def prefix = task.ext.prefix ?:"${meta.id}.ccnvrefqc"
"""
touch ${prefix}.ccnvversions.yml
"""
}
