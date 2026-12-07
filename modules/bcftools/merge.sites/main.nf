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

include {isBlank        }  from "../../../modules/utils/functions.nf"
include {jvarkitJar     } from "../../../modules/utils/functions.nf"


process BCFTOOLS_MERGE_SITES {
label "process_single"
tag "${meta.id?:""}"
afterScript "rm -rf TMP Makefile"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
	tuple val(meta1),path(fasta) //for bctools norm
	tuple val(meta2),path(fai)//for bcftools norm
	tuple val(meta3),path(optional_bed)
	tuple val(meta ),path(vcf_list)
output:
	tuple val(meta),path("*.bcf"),path("*.bcf.csi"),optional:true,emit:bcf
	tuple val(meta),path("*.samples.txt"),optional:true,emit:samples
	path("versions.yml"),emit:versions
script:
        def args1  = task.ext.args1?:""
		def args2  = task.ext.args2?:""
        def prefix = task.ext.prefix?:"${meta.id}.sites"
		def cpus0 = (task.cpus?:1)
"""
set -x
mkdir -p TMP

if ${(vcf_list instanceof List)}
then

cat << __EOF__ | grep -v '^\$' | sort > TMP/jeter1.list 
${(vcf_list instanceof List)? vcf_list.findAll{f->f.name.matches(".*\\.(bcf|vcf|vcf.gz)")}.join("\n"):""}
__EOF__

else
	grep -E '\\.(vcf.gz|bcf)\$' -m1 "${vcf_list}"
	cp "${vcf_list}" TMP/jeter1.list 
fi


#
# use the first sample of each VCF to be sure that samples will be ordered the same way 
# for any downstream bcftools concat
#
cat << '__EOF__' > Makefile
SHELL=/bin/bash

define run

TMP/\$(1).count : \$(2)
	bcftools query -l \$\$< | awk 'BEGIN{FOUND=0;}(NR==1) {printf("%s,\$\$<\\n",\$\$\$\$1);FOUND=1;} END{if(FOUND==0) {printf("NO_GT,\$\$<\\n");} }' >> \$\$@

endef

TMP/jeter3.list :  TMP/jeter2.list
	LC_ALL=C sort -t, -T TMP -k1,1 \$< | cut -d, -f2 > \$@

__EOF__

awk '{printf("\$(eval \$(call run,%s,%s))\\n",NR,\$0);}'  TMP/jeter1.list  >> Makefile


echo -n 'TMP/jeter2.list : ' >> Makefile
awk '{printf(" TMP/%d.count",NR);}'  TMP/jeter1.list >> Makefile
echo >> Makefile
echo '\trm -f \$@' >> Makefile
awk '{printf("\tcat TMP/%d.count >> \$@\\n",NR);}'  TMP/jeter1.list >> Makefile

cat Makefile 1>&2
make -j ${cpus0} 1>&2

cat  TMP/jeter3.list 1>&2
test -s TMP/jeter3.list



cat << '__EOF__' > Makefile
SHELL=/bin/bash
REGIONS=${optional_bed?"--regions-file ${optional_bed}":""}
CPUS1?=1

define run

TMP/merged.\$(1).bcf : \$(2)
	bcftools merge --filter-logic x --force-single ${args1} --no-version --threads  \$(CPUS1) \$(REGIONS) --file-list \$\$< -O u -o \$\$(addsuffix .tmp.bcf,\$\$@) && \\
	bcftools annotate --threads \$(CPUS1) -x "ID,INFO,QUAL" -O u -o \$\$(addsuffix .tmp2.bcf,\$\$@) \$\$(addsuffix .tmp.bcf,\$\$@) && \\
	bcftools norm --fasta-ref \"${fasta}\" --multiallelics -both --old-rec-tag MULTIALLELIC -O b -o \$\$@ \$\$(addsuffix .tmp2.bcf,\$\$@) && \
	bcftools index --threads  \$(CPUS1) -f  \$\$@ && \\
	rm -v \$\$(addsuffix .tmp.bcf,\$\$@) \$\$(addsuffix .tmp2.bcf,\$\$@)

endef

all: TMP/merged.list
__EOF__


SQRT=`awk 'END{X=NR;if(X<10){print(X);} else {z=sqrt(X); print (z==int(z)?z:int(z)+1);}}' TMP/jeter3.list`
		split -a 9 --additional-suffix=.list --lines=\${SQRT} TMP/jeter3.list TMP/chunck.


find TMP/ -type f -name "chunck*.list" | awk '{printf("\$(eval \$(call run,%s,%s))\\n",NR,\$0);}' >> Makefile



echo -n 'TMP/merged.list : ' >> Makefile
find TMP/ -type f -name "chunck*.list" | awk '{printf(" TMP/merged.%d.bcf",NR);}' >> Makefile
echo >> Makefile
echo '\trm -f \$@' >> Makefile
find TMP/ -type f -name "chunck*.list" | awk '{printf("\techo TMP/merged.%d.bcf >> \$@\\n",NR);}' >> Makefile


CPUS1=\$(find TMP/ -type f -name "chunck*.list" |wc -l |awk '{N=${cpus0}/int(\$0);N=int(N);if(N<1) N=1; print N;}' )
CPUS2=\$(echo "\${CPUS1}" |awk '{N=${cpus0}/int(\$0);N=int(N);if(N<1) N=1; print N;}' )

cat Makefile 1>&2

make -n  TMP/merged.list 1>&2

make -j \${CPUS2} CPUS1=\${CPUS1} TMP/merged.list 1>&2


bcftools merge --filter-logic x --force-single --no-version ${args1} --threads ${cpus0} --file-list TMP/merged.list -O u -o TMP/merged.bcf

bcftools query -l TMP/merged.bcf | sort -T TMP > TMP/samples.txt


bcftools view --header-only TMP/merged.bcf > TMP/jeter1  | grep -v "^##contig=" > TMP/jeter2.hdr

cat << 'EOF' >> TMP/jeter2.hdr
##INFO=<ID=N_HET,Number=1,Type=Integer,Description="Number of Heterozygous genotypes">
##INFO=<ID=N_HOM_VAR,Number=1,Type=Integer,Description="Number of Homozygous ALT genotypes">
##INFO=<ID=N_HOM_REF,Number=1,Type=Integer,Description="Number of Homozygous REF genotypes">
##INFO=<ID=N_MISSING,Number=1,Type=Integer,Description="Number of NO_CALL genotypes">
##INFO=<ID=N_FILT,Number=1,Type=Integer,Description="Number of called but FILTERed genotypes">
##INFO=<ID=N_SAMPLES,Number=1,Type=Integer,Description="Number of genotypes">
##INFO=<ID=N_ALT,Number=1,Type=Integer,Description="Number of genotypes with at least one ALT">
##INFO=<ID=AVG_DP,Number=1,Type=Float,Description="Average Depth of called genotypes">
##INFO=<ID=MEDIAN_DP,Number=1,Type=Float,Description="Median Depth of called genotypes">
##INFO=<ID=MIN_DP,Number=1,Type=Integer,Description="Min Depth of called genotypes">
##INFO=<ID=MAX_DP,Number=1,Type=Integer,Description="Max Depth of called genotypes">
##INFO=<ID=AVG_GQ,Number=1,Type=Float,Description="Average Genotype Quality of called genotypes">
##INFO=<ID=MEDIAN_GQ,Number=1,Type=Float,Description="Median Genotype Quality of called genotypes">
##INFO=<ID=VAF_HET,Number=1,Type=Float,Description="Average Heterozygous Allele Fraction for diallelic HET">
##INFO=<ID=VAF_HOM_REF,Number=1,Type=Float,Description="Average Heterozygous Allele Fraction for diallelic HOM_REF">
##INFO=<ID=VAF_HOM_VAR,Number=1,Type=Float,Description="Average Heterozygous Allele Fraction for diallelic HOM_VAR">
##INFO=<ID=MULTI_ALT,Number=1,Type=Integer,Description="Variant was multialleleic. Number of multiallelic ALT">
##INFO=<ID=AF_MISSING,Number=1,Type=Float,Description="AF but considering missing genotype as HOM_REF">
EOF

grep '^#CHROM' TMP/jeter1.hdr >> TMP/jeter2.hdr

# option --fai added 07-12-2026, need to be checked TODO
bcftools reheader  --header TMP/jeter2.hdr TMP/merged.bcf |\\
	bcftools reheader --fai "${fai}" - |\\
	bcftools norm --fasta-ref "${fasta}" --multiallelics -both --old-rec-tag MULTIALLELIC -O v | awk -F '\t' '(\$1 ~ /^#/ || \$5!=\"*\")' |\\
    bcftools  +fill-tags -i 'AC>0'  -- -t "AN,AC,AF,AC_Hom,AC_Het,AC_Hemi,NS" |\\
	java -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP -jar ${jvarkitJar()} vcffilterjdk \\
            -f ${moduleDir}/sites_only.code |\\
	bcftools view ${args2} -G -O u -o TMP/jeter.bcf

# need to sort because norm ?
bcftools sort --max-mem ${task.memory.giga}G  -T TMP/sort -O b -o TMP/${prefix}.bcf TMP/jeter.bcf

bcftools index --threads ${cpus0}  -f  TMP/${prefix}.bcf

mv TMP/${prefix}.bcf ./
mv TMP/${prefix}.bcf.csi ./
mv TMP/samples.txt ./${prefix}.samples.txt



cat << END_VERSIONS > versions.yml
${task.process}:
    bcftools: \$(bcftools version | awk '(NR==1)  {print \$NF}')
END_VERSIONS
"""

stub:
        def prefix = task.ext.prefix?:"${meta.id}"
"""
touch versions.yml ${prefix}.vcf.gz ${prefix}.vcf.gz.tbi ${prefix}.bcf ${prefix}.csi
"""
}
