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

process WGET {
tag "${meta.url} -> ${meta.filename}"
label "process_single"
input:
	val(meta)
output:
	tuple val(meta),path("${meta.filename}"),emit:output
	path("versions.yml"),emit:versions
script:
	if(!(meta.url)) exit(-1,"${task.process} undefined url");
	if(!(meta.filename)) exit(-1,"${task.process} undefined filename");
	if(meta.filename.contains("/")) exit(-1,"${task.process} bad path for filename");
	def gunzip = task.ext.gunzip?:false
	def args1 = task.ext.args1?:""
"""
wget ${args1} -O "./${meta.filename}${gunzip?".gz":""}" "${meta.url}"

if ${gunzip}
then
	gunzip "./${meta.filename}${gunzip?".gz":""}"
fi

# wget preserves timestamp
touch -c "./${meta.filename}${gunzip?".gz":""}"

cat << 'EOF' > versions.yml
${task.process}:
	wget : \$(wget --version |awk 'NR==1' )
EOF
"""
}
