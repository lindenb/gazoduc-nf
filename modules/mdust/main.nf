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

include {parseBoolean} from '../../modules/utils/functions.nf'

/*
    Usage: mdust [<fasta-file>] [-w <wsize>] [-v <cut-off>] [-m N|X|L] [-c] 
       if no <fasta-file> is given, a multi-fasta stream is expected at stdin
       -v default <cut-off> value is 28 (lower values might mask more, 
          but possibly still useful sequence; > 64 will rarely mask poly-triplets)
       -w set maximum word size to <wsize> (default 3)
       -m if fasta output is not disabled by -c, set the masking letter type:
            N ('N', default), X ('X'), L (make lowercase)
       -c output masking coordinates only: 
            seq_name, seqlength, mask_start, mask_end  (tab delimited)
*/

process MDUST {
tag "${meta.id?:""}"
label "process_single"
//afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/mdust.yml"
input:
    tuple val(meta),path(fasta)
output:
    tuple val(meta),path("*.masked.fa"),optional:true,emit:fasta
    tuple val(meta),path("*.bed"),optional:true,emit:bed
    path "versions.yml" ,emit:versions
script:
    def args = task.ext.args?:"-c"
    def prefix = task.ext.prefix?:"${meta.id}.mdust"
"""
mkdir -p TMP

mdust \\
    ${fasta} \\
    ${args} > TMP/jeter.txt

if grep  -q '^>' TMP/jeter.txt
then
    mv -v TMP/jeter.txt "${prefix}.masked.fa"
else
    mv -v TMP/jeter.txt "${prefix}.coordinates.bed"
fi

cat <<-END_VERSIONS > versions.yml
"${task.process}":
    mdust: 2006.10.17
END_VERSIONS
"""

stub:
    def prefix = task.ext.prefix?:"${meta.id}.mdust"
"""
touch versions.yml "${prefix}.masked.fa"
"""
}
