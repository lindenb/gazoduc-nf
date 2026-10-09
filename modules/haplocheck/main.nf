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



haplocheck 1.3.3
https://github.com/genepi/haplocheck
(c) 2020 Sebastian Schoenherr, Hansi Weissensteiner, Lukas Forer

Usage: haplocheck [--help] [--raw] [--version] --out=<out> <vcf>
      <vcf>         VCF File
      --help
      --out=<out>   Output report
      --raw         Write raw report
                      Default: false
      --version

*/

/*  Detects in-sample contamination in mtDNA or WGS sequencing studies by analyzing the mitchondrial content.  */
process HAPLOCHECK {
tag "${meta.id}"
label "process_quick"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/haplocheck.yml"
input:
	tuple val(meta),path(vcf)
output:
	tuple val(meta),path("*.txt"),emit:txt
	tuple val(meta),path("*.html"),emit:html
        path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:"${meta.id}.haplockeck"
    def args1 = task.ext.args1?:""
"""
mkdir -p TMP

haplocheck \\
	${args1} \\
	--raw \\
	--out "${prefix}" \\
	${vcf}


cat << EOF > versions.yml
${task.process}:
	    haplocheck: \$( haplocheck --version | sed -e "s/multiqc, version //g" )
EOF
"""

stub:
"""
mkdir -p "${meta.id}multiqc/${meta.id}_data"
touch "${meta.id}multiqc/${meta.id}_data/jeter.json"
touch multiqc.zip
touch versions.yml
"""
}
