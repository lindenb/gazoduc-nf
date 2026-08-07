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

//include {isBlank        } from "../../../modules/utils/functions.nf"


process SAMTOOLS_BEDGRAPH {
label "process_single"
tag "${meta.id?:""}"
afterScript "rm -rf TMP Makefile"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
	tuple val(meta1),path(fasta) 
	tuple val(meta2),path(fai)
	tuple val(meta3),path(optional_bed)
	tuple val(meta ),path(bam_files)
output:
	tuple val(meta),path("*.bed.gz"),emit:bed
	path("versions.yml"),emit:versions
script:
	def prefix = "${meta.id}.coverage"
	def cpus0 = (task.cpus?:1)
	def args1 = task.ext.args1?:""
	def method = task.ext.method?:"median"
	def sort_arg = task.memory?"-S ${task.memory.kilo}":""
"""
mkdir -p TMP

if ${(bam_files instanceof List)}
then

cat << __EOF__ | grep -v '^\$' | sort > TMP/jeter1.list 
${(bam_files instanceof List)? bam_files.findAll{f->f.name.matches(".*\\.(bam|cram)")}.join("\n"):""}
__EOF__

else

	grep -E '\\.(bam|cram)\$' -m1 "${bam_files}"
	cp "${bam_files}" TMP/jeter1.list 
fi

test -s TMP/jeter1.list 

cat  TMP/jeter1.list |\\
	awk '
	BEGIN {
		printf("SHELL:=/bin/bash\\n");
		printf("all : TMP/all.cov\\n");
		}
		{
		n = NR;
		fn=sprintf("TMP/%d.cov", n);
		printf("%s : %s\\n", fn, \$0);
		printf("\tsamtools depth --reference ${fasta} ${args1} -a ${optional_bed?"-b ${optional_bed}":""} -o \$@ \$<\\n"); 
		files[n] = fn;
		}
	END	{
		printf("TMP/all.cov : ");
		for(i=1;i<=NR;i++) printf(" %s", files[i]);
		printf("\\n");
		printf("\trm -f \$@\\n");
		for(i=1;i<=NR;i++) printf("\tcat %s >> \$@\\n", files[i]);
		printf("\\n");
		}
	
	' > Makefile




make -j ${cpus0} 1>&2



sort -T TMP  ${sort_arg} -t '\t' -k1,1 -k2,2 TMP/all.cov |\\
	datamash -g 1,2 ${method} 3 |\\
	awk -F '\t' '{printf("%s\t%d\t%s\t%s\\n",\$1,int(\$2)-1,\$2,\$3);}' |\\
	sort -T TMP ${sort_arg} -t '\t' -k1,1 -k2,2n |\\
	awk -F '\t' '
	BEGIN{
			OFS="\t";
			}
	(NR==1) {
		chr=\$1;s=\$2;e=\$3;v=\$4;
		next;
		}
		{
	  	if(\$1==chr && \$2==e && \$4==v){
			e=\$3;
			}
  		else
			{
			print chr,s,e,v; 
			chr=\$1;s=\$2;e=\$3;v=\$4;
			}
		}
	END	{
		if(NR>0) print chr,s,e,v;
		}' |\\
	bgzip > TMP/jeter.bed.gz

mv TMP/jeter.bed.gz "${prefix}.${method}.bed.gz"

cat << END_VERSIONS > versions.yml
"${task.process}":
	samtools: "\$(samtools version | awk '(NR==1) {print \$NF;}')"
END_VERSIONS
"""
}

