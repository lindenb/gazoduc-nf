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


process APPLY_EXOMISER {
tag "${meta.id}"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta1 ),path(database)
	tuple val(meta2 ),path(phenotype)
	tuple val(meta3 ),path(exomiser)
    tuple val(meta4 ),path(phenopacket)
    tuple val(meta5 ),path(pedigree)
    tuple val(meta6 ),path(application_properties)
    tuple val(meta7 ),path(analysis)
    tuple val(meta  ),path(vcf)
output:
    tuple val(meta),path("results/*.html"),optional:true,emit:html
    tuple val(meta),path("results/*.jsonl"),optional:true,emit:jsonl
    tuple val(meta),path("results/*.parquet"),optional:true,emit:parquet
	path("versions.yml"),emit:versions
script:
    def jvm =  task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP  -XX:-UsePerfData"
    def ucsc_name = task.ext.ucsc_name?:"${meta1.ucsc_name}"
    def args1 = task.ext.args1?:""
"""
mkdir -p TMP/results

java ${jvm} \\
    ${application_properties?"-Dspring.config.location=\${PWD}/${application_properties}":""} \\
    -Dexomiser.phenotype.data-directory=${database.toRealPath()} \\
    -Dexomiser.phenotype.data-directory=${phenotype.toRealPath()} \\
    -jar ${exomiser}/*.jar \\
    analyse \\
    ${args1} \\
    --sample ${phenopacket} \\
    ${vcf?"--vcf \"${vcf}\"":""} \\
    ${analysis?"--analysis \"${analysis}\"":""} \\
    ${pedigree?"--ped \"${pedigree}\"":""} \\
    --assembly "${ucsc_name}" \\
    --output-directory "\${PWD}/TMP/results"

mv -v TMP/results/*.html ./ || true
mv -v TMP/results/*.jsonl ./ || true
mv -v TMP/results/*.parquet ./ || true

cat << EOF > versions.yml
${task.process}:
    x: todo
EOF
"""
stub:
"""
touch versions.yml
"""
}
