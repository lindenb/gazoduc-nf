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


process CAT {
tag "${meta.id}"
label "process_single"
afterScript "rm -rf TMP"
input:
        tuple val(meta),path(input_files)
output:
        tuple val(meta),path("*.concat.*"),optional:true,emit:output
        path("versions.yml"),emit:versions
script:
	def concat_n_files = task.ext.concat_n_files?:100
        def args1 = task.ext.args1?:""
	def cmd1 = task.ext.cmd1?:"cat"
	def cmd2 = task.ext.cmd2?:"cat"
	def prefix = task.ext.prefix?:"${meta.id}"
	def suffix = task.ext.suffix?:"txt"
	def ignore_empty = "${task.ext.ignore_empty}".toBoolean()
"""
mkdir -p TMP

if ${(input_files instanceof List)}
then

cat << EOF | grep -v '^\$' > TMP/jeter.list
${input_files.join("\n")}
EOF

else

echo "${input_files}" > TMP/jeter.list

fi

xargs ${args1} -a TMP/jeter.list -L ${concat_n_files} ${cmd1} | ${cmd2} > TMP/concat.data

if ${ignore_empty?"test -s TMP/concat.data":"true"}
then
	mv -v TMP/concat.data "${prefix}.concat.${suffix}"
fi

touch versions.yml
sleep 2
"""
stub:
	def prefix = task.ext.prefix?:"${meta.id}"
	def suffix = task.ext.suffix?:"txt"
"""
touch versions.yml ${prefix}.concat.${suffix}
"""
}
