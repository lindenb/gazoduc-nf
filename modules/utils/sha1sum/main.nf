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
process SHA1SUM {
label "process_single"
afterScript "rm -rf TMP"
tag "${meta.id}"
input:
    tuple val(meta),path(filein)
output:
    tuple val(meta),path("*.sha1"),emit:sha1
    path("versions.yml"),emit:versions
script:
    def args1  = task.ext.args1?:""
"""
sha1sum ${args1} "${filein}" > "${filein.name}.sha1"

cat << END_VERSIONS > versions.yml
"${task.process}":
	sha1sum: \$(sha1sum --version | awk '(NR==1)')
END_VERSIONS
"""
stub:
"""
touch versions.yml "${filein.name}.sha1"
"""
}
