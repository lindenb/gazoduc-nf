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

process DRAGEN_OUTPUT_DIRECTORY {
tag "${directory.name}"
label "process_single"
input:
    tuple val(meta),path(directory)
output:
    tuple val(meta),path("*.json"),emit:json
    tuple val(meta),path("*.tsv"),emit:table
    path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:"${meta.id}.dragen"
    def dir_full_path = "${directory.toRealPath().toString()}"
    def sample  = task.ext.sample?:"${directory.name}"
"""
test -d "${dir_full_path}"


find "${dir_full_path}"  -maxdepth 1 -type f  -name "${sample}.*" |\\
    awk -F '/' '{
        F=\$NF;
        SN="${sample}.";
        if(SN!=substr(F,1,length(SN))) next;
        TYPE=substr(F,length(SN)+1);
        gsub(/[^A-Za-z0-9]+/,"_",TYPE);
        print TYPE"\t"\$0;
        }' | sort -t '\t' -T . -k1,1 | uniq > jeter.txt

echo "sample\t${sample}" >>  jeter.txt
echo "id\t${meta.id?:sample}" >>  jeter.txt

awk -F '\t' '
BEGIN {
    printf("{");
    }
    {
    printf("%s \\"%s\\": \\"%s\\" ",(NR==1?"":","),\$1,\$2);
    }

END {
    printf("}\\n");
    }
' jeter.txt > ${prefix}.json

cut -f1 jeter.txt | paste -sd '\t' >  ${prefix}.tsv
cut -f2 jeter.txt | paste -sd '\t' >> ${prefix}.tsv

rm jeter.txt

touch versions.yml
"""
stub:
    def prefix = task.ext.prefix?:"${meta.id}.dragen"
"""
touch versions.yml
echo '{}' >  "${prefix}.json"
touch  "${prefix}.tsv"
"""
}
