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
include { parseBoolean } from '../../utils/functions.nf'

process BEDTOOLS_CONCAT {
label "process_single"
tag "${meta.id?:""}"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta ),path(bed_files)    
output:
	tuple val(meta),path("*.bed"),optional:true,emit:bed
    tuple val(meta),path("*.bed.gz"),path("*.bed.gz.tbi"),optional:true,emit:tabix
	path("versions.yml"),emit:versions
script:	
    def prefix = task.ext.prefix?:"${meta.id}.concat"
    def with_tabix = parseBoolean(task.ext.with_tabix?:false)
    // def args = task.ext.args?:""
    def cmd1 = task.ext.cmd1?:"cat"
    def cmd2 = task.ext.cmd2?:"cat" /* downstream command */
"""
hostname 1>&2
mkdir -p TMP

cat << __EOF__ | grep -v '^\$' | sort > TMP/jeter.list
${bed_files.join("\n")}
__EOF__

cat TMP/jeter.list | while read F
do
    if [[ "\${F}" == *.gz ]] || [[ "\${F}" == *.bgz ]]
    then
        gunzip -c "\$F" | ${cmd1} >> TMP/jeter.bed
    else
        cat "\$F" | ${cmd1} >> TMP/jeter.bed
    fi
done

sort -S ${task.memory.kilo} -T TMP -t '\t' -k1,1 -k2,2n TMP/jeter.bed |\\
    ${cmd2} > TMP/jeter2.bed

mv -v TMP/jeter2.bed TMP/jeter.bed

if ${with_tabix}
then
    bgzip TMP/jeter.bed
    tabix -f -p bed TMP/jeter.bed.gz
    mv -v TMP/jeter.bed.gz ${prefix}.bed.gz
    mv -v TMP/jeter.bed.gz.tbi ${prefix}.bed.gz.tbi
else
    mv -v TMP/jeter.bed ${prefix}.bed
fi


cat << EOF > versions.yml
${task.process}:
	bedtools: "\$(bedtools --version | awk '{print \$NF}')"
EOF
"""

stub:
    def prefix = task.ext.prefix?:"${meta.id}.concat"
"""
touch "${prefix}.bed"  versions.yml  "${prefix}.bed.gz"  "${prefix}.bed.gz.tbi"
"""
}
