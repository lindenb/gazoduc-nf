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
process BCTOOLS_SETGT {
    label "process_single"
    tag "${meta.id}"
    conda "${moduleDir}/../../../conda/bcftools.yml"
    afterScript "rm -rf TMP"
    input:
        tuple val(meta),path(vcf)
    output:
        tuple val(meta),path("*.vcf.gz"),optional:true,emit:vcf
        tuple val(meta),path("*.bcf")   ,optional:true,emit:bcf
        path("versions.yml"),emit:versions
    script:
        def prefix = task.ext.prefix?:"${meta.id}.setgt"
        def args1 = task.ext.args1?:""
        def args2 = task.ext.args2?:""
	def format_out = task.ext.format_out?:"z"
	def is_bcf = format_out.contains("b")
	def suffix = (is_bcf?"bcf":"vcf.gz")
        if(args2.trim().isEmpty()) exit(-1,"do task.ext.args2 defined for ${task}")
    """
    mkdir -p TMP

    bcftools +setGT \\
	${args1} \\
        -O "${format_out}" \\
        -o "TMP/jeter.${suffix}" \\
        "${vcf}" \\
        -- \\
        ${args2}

    mv TMP/jeter.${suffix} ${prefix}.${suffix}


cat << END_VERSIONS > versions.yml
"${task.process}":
	bcftools: "\$(bcftools version | awk '(NR==1) {print \$NF;}')"
END_VERSIONS
    """

stub:
	def prefix = task.ext.prefix?:"${meta.id}.setgt"
        def args2= task.ext.args2?:""
        if(args2.trim().isEmpty()) exit(-1,"do task.ext.args2 defined for ${task}")
"""
touch versions.yml ${prefix}.vcf.gz
"""
}
