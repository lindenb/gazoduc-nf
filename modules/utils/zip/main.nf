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


process ZIP {
label "process_single"
tag "${meta.id}"
input:
	tuple val(meta),path(L)
output:
	tuple val(meta),path("*.zip"),emit:zip
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}"
	def compression_level = task.ext.level?:"5"
	def has_image = L.collect{t->t.name.toLowerCase()}.any{t->t.matches(".*\\.(pdf|png|git|jpg|jpeg)") }
	def has_index = L.any{t->t.name=="index.html" }
"""


mkdir -p "${prefix}.archive"

cat << EOF | grep -v '^\$' | while read F ; do ln -v -s "\${PWD}/\${F}" "./${prefix}.archive/" ; done
${L.join("\n")}
EOF

## generate index.html one can find any images
if ${has_image && !has_index}
then

cat << 'EOF' >> "./${prefix}.archive/index.html"
<html><head><title>${prefix}</title></head><body><div><ol>
${L.sort().findAll{t->t.name.toLowerCase().matches(".*\\.(png|git|jpg|jpeg)")}.collect{t->"<li><b>${t.name}</b>:<br/><a target=\"_blank\" title=\"${t.name}\" href=\"${t.name}\"><img width=\"200px\" src=\"${t.name}\" alt=\"${t.name}\"/></a></li>"}.join("\n")}
${L.sort().findAll{t->t.name.toLowerCase().matches(".*\\.(pdf)")}.collect{t->"<li><a title=\"${t.name}\" href=\"${t.name}\">${t.name}</a></li>"}.join("\n")}
</ol></div></body></html>
EOF


fi

zip -r -${compression_level} "${prefix}.archive.zip" "${prefix}.archive/"

cat << EOF > versions.yml
"${task.process}"
	zip: \$(zip --version | grep "This is")
EOF
"""
stub:
	def prefix = task.ext.prefix?:"${meta.id}"
"""
touch "${prefix}.archive.zip" versions.yml
"""
}
