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
include { jvarkitJar  } from '../../../modules/utils/functions.nf'

process VCF_FOR_IGV {
    label "process_single"
    tag "${meta.id}"
    conda "${moduleDir}/../../../conda/bioinfo.01.yml"
    afterScript "rm -rf TMP"
    input:
        tuple val(meta1),path(fasta)
        tuple val(meta2),path(fai)
        tuple val(meta3),path(dict)
        tuple val(meta4),path(samplesheet)  // Lines which should be appended to the VCF header
        tuple val(meta ),path(vcf)
    output:
        tuple val(meta),path("*.json"),emit:json
        tuple val(meta),path("*.zip"),optional:true,emit:igv_sessions
        path("versions.yml"),emit:versions
    script:
        def prefix = task.ext.prefix?:"${meta.id}.vcf4igv"
        def args1 = task.ext.args1?:""
        def args2 = task.ext.args2?:""
        def jvm =  task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP  -XX:-UsePerfData"
        def jvarkit = task.ext.jvarkit?:"java ${jvm} -jar ${jvarkitJar()}"// TODO update when conda released

    """
    mkdir -p TMP
    mkdir -p "TMP/${prefix}.igv_sessions"
    bcftools view ${args1} "${vcf}" |\\
            ${jvarkit} vcf4igv  \\
            ${args2} \\
            --session-dir "TMP/${prefix}.igv_sessions" \\
            -R "${fasta}" \\
            --samplesheet "${samplesheet}" |\\
                python3 -m json.tool > TMP/jeter.json
    
    mv -v TMP/jeter.json "${prefix}.json"
    (cd TMP &&  zip -r9 ${prefix}.zip "${prefix}.igv_sessions" || true)
    mv TMP/${prefix}.zip ./ || true

cat << END_VERSIONS > versions.yml
"${task.process}":
	jvarkit: "\$(${jvarkit} --version)"
    bcftools: "\$(bcftools version | awk '(NR==1) {print \$NF;}')"
END_VERSIONS
"""
stub:
    def prefix = task.ext.prefix?:"${meta.id}.vcf4igv"
"""
touch versions.yml ${prefix}.json
"""
}
