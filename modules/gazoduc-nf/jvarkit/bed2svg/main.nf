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
include { isBlank     } from '../../../../modules/utils/functions.nf'
include { jvarkitJar  } from '../../../../modules/utils/functions.nf'

process BED_TO_SVG {
	label "process_single"
	tag "${meta.id?:""} "
	afterScript "rm -rf TMP"
	conda "${moduleDir}/../../../../conda/bioinfo.01.yml"
	input:
        tuple val(meta1),path(dict)
        tuple val(meta2),path(cytband_opt)
        tuple val(meta ),path(files)//one or more vcf/bed files
	output:
		tuple val(meta), path("*.svg"),emit:svg
		path("versions.yml"),emit:versions
	script:
		def args1 = task.ext.args1?:""
        def prefix = task.ext.prefix?:"${meta.id}.bed2svg"
        def jvm =  task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP  -XX:-UsePerfData"
	//def with_dict = (task.ext.with_dict?:true).toBoolean()
        def jvarkit = task.ext.jvarkit?:"java ${jvm} -jar ${jvarkitJar()}"// TODO update when conda released

"""
hostname 1>&2
mkdir -p TMP

cat << 'EOF' > TMP/jeter.list
${files.findAll{f->f.name.matches(".*\\.(bed|bed\\.gz|vcf|vcf\\.gz)")}.join("\n")}
EOF

test -s TMP/jeter.list

${jvarkit} bed2svg  \\
		${cytband_opt?"--cytoband \"${cytband_opt}\"":""} \\
		-R "${dict}" \\
		${args1} \\
		TMP/jeter.list > TMP/jeter.svg


mv TMP/jeter.svg ${prefix}.svg

cat << EOF > versions.yml
${task.process}:
	jvarkit: "\$(${jvarkit} --version)"
EOF
"""
	
stub: 
        def prefix = task.ext.prefix?:"${meta.id}.bed2svg"
"""
touch versions.yml ${prefix}.svg
"""
}
