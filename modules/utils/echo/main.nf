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
include { parseBoolean } from '../../../modules/utils/functions.nf'

process ECHO {
label "process_single"
input:
    val(meta)
output:
    tuple val(meta),path("*.txt"),emit:output
    path("versions.yml"),emit:versions
script:
    def here_document = (meta.here_document!=null && "${meta.here_document}".toBoolean())?true:(task.ext.here_document!=null && ("${task.ext.here_document}".toBoolean()))
    def message =  "${meta.message?:(task.ext.message?:"")}"
    def args1 = "${meta.args1?:(task.ext.args1?:"")}"
    def cmd1 = "${meta.cmd1?:(task.ext.cmd1?:"cat")}"
    def prefix = meta.prefix?:(task.ext.prefix?:"${message.md5()}")
if(here_document)
"""
cat << '__EOF__' | ${cmd1} > ${prefix}.txt
${message}
__EOF__

cat << EOF > versions.yml
${task.process}:
    echo : \$(bash --version |awk '(NR==1)' )
EOF
"""

else

"""
echo ${args1} '${message}'  | ${cmd1} > ${prefix}.txt

fi

cat << EOF > versions.yml
${task.process}:
    echo : \$(bash --version |awk '(NR==1)' )
EOF
"""
}
