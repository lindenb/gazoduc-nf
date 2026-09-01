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
process MERGE_BEDS {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/goleft.yml"

input:
    tuple val(meta),path(bed_files)
output:
    tuple val(meta),path("*.bed.gz"),path("*.bed.gz.tbi"),emit:bed
    path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:"${meta.id}.merge"
"""
mkdir -p TMP
set -x

cat << EOF | grep '.gz\$' | sort -T TMP > TMP/jeter.list
${bed_files.join("\n")}
EOF

test -s TMP/jeter.list

cat << 'EOF' > TMP/jeter.awk
BEGIN	{
	FS="\t";
	}
	{
	printf("%s|%s|%s",\$1,\$2,\$3);
	for(i=4;i<=NF;i++) {
		printf("\t%s",\$i);
		}
	printf("\\n");
	}
EOF


cat TMP/jeter.list | while read F
do
	gunzip -c "\${F}" |\\
		awk -f  TMP/jeter.awk  |\\
		sort -S ${task.memory.kilo} -t '\t' -k1,1 -T TMP  > TMP/jeter0.bed

	if ! test -f TMP/jeter.bed
	then

		mv -v TMP/jeter0.bed TMP/jeter.bed	

	else
		head -n 2 TMP/jeter.bed  1>&2
		head -n 2 TMP/jeter0.bed  1>&2

		join -t '\t' -1 1 -2 1 -e '0.0' TMP/jeter0.bed TMP/jeter.bed |\\
			sort -S ${task.memory.kilo} -t '\t' -k1,1 -T TMP > TMP/jeter2.bed

		rm -v TMP/jeter0.bed
		mv -v TMP/jeter2.bed TMP/jeter.bed
		
	fi

	head  -n 2 TMP/jeter.bed   1>&2

done

tr "|" "\t" < TMP/jeter.bed | sort -S ${task.memory.kilo} -T TMP  -t '\t' -k1,1 -k2,2n > TMP/jeter2.bed
mv TMP/jeter2.bed TMP/jeter.bed
head  -n 2 TMP/jeter.bed   1>&2

# check there is only one number of cols
test \$(awk '{print NF}' TMP/jeter.bed | uniq | sort | uniq | wc -l) -eq 1

mv -v TMP/jeter.bed "TMP/${prefix}.bed"

bgzip "TMP/${prefix}.bed"

tabix -f -p bed "TMP/${prefix}.bed.gz"

mv TMP/*.gz ./
mv TMP/*.gz.tbi ./

cat << END_VERSIONS > versions.yml
"${task.process}":
        tabix: \$(tabix  --version |  awk '(NR==1){print \$NF}')
END_VERSIONS
"""

stub:
 def prefix = task.ext.prefix?:meta.id+".merge"
"""
touch versions.yml  ${prefix}.bed.gz.tbi
echo -e "chrom\tstart\tend\tS1\tS2\tS3\tS4" > ${prefix}.bed
gzip ${prefix}.bed
"""
}
