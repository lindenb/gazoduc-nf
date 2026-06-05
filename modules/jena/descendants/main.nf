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

process JENA_DESCENDANTS {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
    tuple val(meta1),path(jena_executable)
	tuple val(meta2),path(jena_database)
    tuple val(meta3),path(opt_exclude)
    tuple val(meta ),path(terms)
output:
	tuple val(meta),path("*.tsv"),emit:children
	path("versions.yml"),emit:versions
script:
    def jvm =  task.ext.jvm?:"-Djdk.xml.entityExpansionLimit=0 -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP  -XX:-UsePerfData"
	def f1 = file(jena_executable.toRealPath());
	def f2 = f1.parent.toRealPath();
	def prefix = task.ext.meta?:"${meta.id}.children"
	def args1 = task.ext.args1?:""
	def cmd1 = task.ext.cmd1?:"cat"
	def cmd2 = task.ext.cmd2?:"cat"
"""
mkdir -p TMP/TMP2

# give a chance to change the input
grep -v '^#'  ${terms} | ${cmd1} > TMP/jeter.terms

cp -v  "${moduleDir}/Minikit.java" "TMP/TMP2/Minikit.java"
javac -cp 'TMP:${f2}/../lib/*' -sourcepath TMP/TMP2 TMP/TMP2/Minikit.java
jar cvf TMP/minikit.jar -C TMP/TMP2 .

java ${jvm} -cp 'TMP/minikit.jar:TMP:${f2}/../lib/*' Minikit \\
	${args1} \\
	${opt_exclude?"--exclude \"${opt_exclude}\"":""} \\
	-f TMP/jeter.terms \\
	${jena_database} |\\
	${cmd2} > TMP/jeter.tsv

mv -v  TMP/jeter.tsv "${prefix}.tsv"

cat << EOF > versions.yml
"${task.process}"
	java : \$(java -version)
	javac : \$(javac -version)
EOF
"""

stub:
	def prefix = task.ext.meta?:"${meta.id}.children"
"""
touch versions.yml ${prefix}.tsv
"""
}
