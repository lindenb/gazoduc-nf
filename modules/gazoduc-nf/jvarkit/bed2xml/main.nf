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

process BED_TO_XML {
	label "process_single"
	tag "${meta.id?:""} "
	afterScript "rm -rf TMP"
	conda "${moduleDir}/../../../../conda/bioinfo.01.yml"
	input:
        tuple val(meta1),path(opt_dict)
        tuple val(meta ),path(bed)
	output:
		tuple val(meta), path("*.xml"),emit:xml
		tuple val(meta), path("*.out.dict"),optional:true,emit:dict
		path("versions.yml"),emit:versions
	script:
	def args1 = task.ext.args1?:""
	def cmd1  = task.ext.cmd1?:""
        def prefix = task.ext.prefix?:"${meta.id?:bed.baseName}.bed2xml"
        def jvm =  task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP  -XX:-UsePerfData"
        def with_validation = (task.ext.with_validation?:true).toBoolean()
	def with_dict = (task.ext.with_dict?:true).toBoolean()
        def jvarkit = task.ext.jvarkit?:"java ${jvm} -jar ${jvarkitJar()}"// TODO update when conda released

 """
	hostname 1>&2
    mkdir -p TMP

    ${bed.name.endsWith(".gz")?"gunzip -c":"cat"} ${bed} |\\
    ${isBlank(cmd1)?"":"${cmd1} |"} \\
    ${jvarkit} bed2xml  \\
            ${opt_dict?"-R ${opt_dict}":""} \\
	    ${(opt_dict?true:false) && with_dict?"--dict-out ${prefix}.out.dict":""} \\
            ${args1} > TMP/jeter.xml

    
    if ${with_validation}
    then
        xmllint  --nonet --noout  TMP/jeter.xml
    fi

    cp TMP/jeter.xml ${prefix}.xml

cat << EOF > versions.yml
${task.process}:
	jvarkit: "\$(${jvarkit} --version)"
    xmllint: \$(xmllint --version 2>&1 |awk '(NR==1) {print \$NF;}')
EOF
	"""
	
stub: 
        def prefix = task.ext.prefix?:"${meta.id?:bed.baseName}.bed2xml"
"""
touch versions.yml ${prefix}.xml ${prefix}.out.dict
"""
}
