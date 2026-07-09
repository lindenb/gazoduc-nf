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
include { isBlank      } from '../../../modules/utils/functions.nf'
include { verify       } from '../../../modules/utils/functions.nf'
include { parseBoolean } from '../../../modules/utils/functions.nf'

process SPLIT_INTERVALS {
label "process_short"
tag "${meta.id?:""}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.02.yml"
input:
    tuple val(meta1),path(fasta)
    tuple val(meta2),path(fai)
    tuple val(meta3),path(dict)
    tuple val(meta ),path(intervals) // can be bed, interval_list,vcf etc...
output:
    tuple val(meta),path("*.bed",arity: '0..*'),optional:true,emit:beds
    tuple val(meta),path("*.interval_list",arity: '0..*'),optional:true,emit:intervals
    path("versions.yml"),emit:versions
script:
   def prefix = task.ext.prefix?:"${meta.id}.split"
   def args1 = task.ext.args1?:""
   verify(!isBlank(args1),"SPLIT_INTERVALS undefined args1")
   def args2 = task.ext.args2?:"--SORT true"
   def jvm = task.ext.jvm?:"-XX:-UsePerfData -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP"
   def with_bed = parseBoolean(task.ext.with_bed?:true)
"""	
	hostname 1>&2
	mkdir -p TMP/INTERVALS TMP/BEDS

    gatk --java-options "${jvm}" SplitIntervals \\
        -R ${fasta} \\
        ${args1} \\
        --interval-file-prefix "${prefix}." \\
        ${(intervals instanceof List)? intervals.collect{f->"-L \"${f.name}\""}.join(" "):"-L \"${intervals}\""} \\
        -O TMP/INTERVALS

if ${with_bed}
then
    find TMP/INTERVALS -type f -name "*.interval_list" | while read F
        do
            mkdir -p TMP
            gatk --java-options "${jvm}" IntervalListToBed \\
                --INPUT "\${F}" \\
                --OUTPUT  "./\${F##*/}.bed" \\
                ${args2}
        done
else
    find TMP/INTERVALS -type f -name "*.interval_list" | while read F
    do
        mv -v "\${F}" "./\${F##*/}" 
    done
fi

cat << END_VERSIONS > versions.yml
"${task.process}":
	bcftools: "\$(bcftools version | awk '(NR==1) {print \$NF;}')"
END_VERSIONS
"""

stub:
   //def prefix = task.ext.prefix?:"${meta.id}.spit"
"""
touch versions.yml
"""
}
