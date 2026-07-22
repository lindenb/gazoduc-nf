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

include {isBlank    } from '../../../modules/utils/functions.nf'
include {jvarkitJar } from '../../../modules/utils/functions.nf'

/*


>>> 2
$1                         #ISCA ID : ISCA-46757
$2                 ISCA Region Name : 21q21.3 region (includes APP)
$3                         cytoBand : 21q21.3
$4                 Genomic Location : chr21:25734570-26573286
$5         Haploinsufficiency Score : 0
$6   Haploinsufficiency Description : No evidence available
$7         Haploinsufficiency PMID1 : 
$8         Haploinsufficiency PMID2 : 
$9         Haploinsufficiency PMID3 : 
$10        Haploinsufficiency PMID4 : 
$11        Haploinsufficiency PMID5 : 
$12        Haploinsufficiency PMID6 : 
$13         Triplosensitivity Score : 3
$14   Triplosensitivity Description : Sufficient evidence for dosage pathogenicity
$15         Triplosensitivity PMID1 : 19684239
$16         Triplosensitivity PMID2 : 21193246
$17         Triplosensitivity PMID3 : 37170141
$18         Triplosensitivity PMID4 : 
$19         Triplosensitivity PMID5 : 
$20         Triplosensitivity PMID6 : 
$21             Date Last Evaluated : 2025-10-27
$22   Haploinsufficiency Disease ID : 
$23    Triplosensitivity Disease ID : 
<<< 2


>>> 1639
$1                     #Gene Symbol : ZNF81
$2                          Gene ID : 347344
$3                         cytoBand : Xp11.23
$4                 Genomic Location : chrX:47836902-47925627
$5         Haploinsufficiency Score : 0
$6   Haploinsufficiency Description : No evidence available
$7         Haploinsufficiency PMID1 : 
$8         Haploinsufficiency PMID2 : 
$9         Haploinsufficiency PMID3 : 
$10        Haploinsufficiency PMID4 : 
$11        Haploinsufficiency PMID5 : 
$12        Haploinsufficiency PMID6 : 
$13         Triplosensitivity Score : 0
$14   Triplosensitivity Description : No evidence available
$15         Triplosensitivity PMID1 : 
$16         Triplosensitivity PMID2 : 
$17         Triplosensitivity PMID3 : 
$18         Triplosensitivity PMID4 : 
$19         Triplosensitivity PMID5 : 
$20         Triplosensitivity PMID6 : 
$21             Date Last Evaluated : 2012-10-29
$22   Haploinsufficiency Disease ID : 
$23    Triplosensitivity Disease ID : 
<<< 1639


*/

process DOSAGE_SENSIVITY_DOWNLOAD {
tag "${meta.id}"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
    tuple val(meta),path(dict)
output:
    tuple val(meta),path("*.hi.bed.gz"),path("*.hi.bed.gz.tbi"),emit:hi_tabix
    tuple val(meta),path("*.hi.columns.txt"),emit:hi_columns
    tuple val(meta),path("*.hi.headers.txt"),emit:hi_headers
    tuple val(meta),path("*.ti.bed.gz"),path("*.ti.bed.gz.tbi"),emit:ti_tabix
    tuple val(meta),path("*.ti.columns.txt"),emit:ti_columns
    tuple val(meta),path("*.ti.headers.txt"),emit:ti_headers
    path("versions.yml"),emit:versions
script:
         
        def url1 = task.ext.url1?:""
        if(isBlank(url1) && !isBlank(meta.ucsc_name)) {
            if(meta.ucsc_name=="hg19") url1="https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh37.tsv"
            else if(meta.ucsc_name=="hg38") url1="https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv"
            }
        def url2 = task.ext.url2?:""
        if(isBlank(url2) && !isBlank(meta.ucsc_name)) {
            if(meta.ucsc_name=="hg19") url2="https://ftp.clinicalgenome.org/ClinGen_region_curation_list_GRCh37.tsv"
            else if(meta.ucsc_name=="hg38") url2="https://ftp.clinicalgenome.org/ClinGen_region_curation_list_GRCh38.tsv"
            }

        def prefix = task.ext.prefix?:"${meta.id}.dosage_sensivity"
        def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g  -XX:-UsePerfData -Djava.io.tmpdir=TMP"
        def jvarkit = task.ext.jvarkit?:"java ${jvm} -jar ${jvarkitJar()}"

"""
mkdir -p TMP

touch TMP/jeter.bed TMP/jeter.txt

if ${!isBlank(url1)}
then

    curl -L -o TMP/jeter.tsv "${url1}"
    grep -q -F '#Gene Symbol\tGene ID\tcytoBand\tGenomic Location\tHaploinsufficiency Score\tHaploinsufficiency Description'  TMP/jeter.tsv
    cat TMP/jeter.tsv >> TMP/jeter.txt

fi


if ${!isBlank(url2)}
then

    curl -L -o TMP/jeter.tsv "${url2}"
    grep -q -F '#ISCA ID\tISCA Region Name\tcytoBand\tGenomic Location\tHaploinsufficiency Score\tHaploinsufficiency Description'  TMP/jeter.tsv
    cat TMP/jeter.tsv >> TMP/jeter.txt

fi

## PROCESS HAPLOINSUFICIENCY
awk -F '\t' '
    /^#/ {next;}
    {
    if(\$5=="") next;
    if(\$5=="Not yet evaluated") next;
    if(\$6=="No evidence available") next;
    split(\$4,a,/[:-]/);
    printf("%s\t%d\t%s\t%s\t%s\t%s\t%s\\n",a[1],int(a[2])-1,a[3], \$1, \$5, (\$6==""?".":\$6),(\$22==""?".":\$22));
    }' TMP/jeter.txt |\\
    tr " " "_" > TMP/jeter.bed



${jvarkit} bedrenamechr -f "${dict}" --column 1 --convert SKIP  TMP/jeter.bed |\\
    LC_ALL=C sort -T TMP -t '\t' -S ${task.memory.kilo} -k1,1 -k2,2n |\\
    bgzip > TMP/${prefix}.hi.bed.gz

tabix -f -p bed TMP/${prefix}.hi.bed.gz

mv TMP/${prefix}.hi.bed.gz ./
mv TMP/${prefix}.hi.bed.gz.tbi ./


cat << EOF > ${prefix}.hi.columns.txt
CHROM
POS
END
DS_NAME unique
DS_HI_SCORE max
DS_HI_DESC unique
DS_HI_DISEASE unique
EOF



cat << EOF > ${prefix}.hi.headers.txt
##INFO=<ID=DS_NAME,Number=.,Type=String,Description="Region/Gene name for clinical genome Dosage Sensitivity  from https://clinicalgenome.org/">
##INFO=<ID=DS_HI_SCORE,Number=1,Type=Integer,Description="Haploinsufficiency Score from https://clinicalgenome.org/">
##INFO=<ID=DS_HI_DESC,Number=.,Type=String,Description="Haploinsufficiency Description from https://clinicalgenome.org/">
##INFO=<ID=DS_HI_DISEASE,Number=.,Type=String,Description="Haploinsufficiency Disease ID from https://clinicalgenome.org/">
EOF



## PROCESS Triplosensitivity


awk -F '\t' '
    /^#/ {next;}
    {
    if(\$13=="") next;
    if(\$13=="Not yet evaluated") next;
    if(\$14=="No evidence available") next;
    split(\$4,a,/[:-]/);
    printf("%s\t%d\t%s\t%s\t%s\t%s\t%s\\n",a[1],int(a[2])-1,a[3], \$1, \$13, (\$14==""?".":\$14),(\$23==""?".":\$23));
    }' TMP/jeter.txt |\\
    tr " " "_" > TMP/jeter.bed


${jvarkit} bedrenamechr -f "${dict}" --column 1 --convert SKIP  TMP/jeter.bed |\\
    LC_ALL=C sort -T TMP -t '\t' -S ${task.memory.kilo} -k1,1 -k2,2n |\\
    bgzip > TMP/${prefix}.ti.bed.gz

tabix -f -p bed TMP/${prefix}.ti.bed.gz

mv TMP/${prefix}.ti.bed.gz ./
mv TMP/${prefix}.ti.bed.gz.tbi ./

sed 's/DS_HI_/DS_TS_/' ${prefix}.hi.columns.txt > ${prefix}.ti.columns.txt
sed 's/=DS_HI_/=DS_TS_/;s/Haploinsufficiency/Triplosensitivity/' ${prefix}.hi.headers.txt > ${prefix}.ti.headers.txt



cat << EOF > versions.yml
${task.process}:
    url1 : ${url1}
    url2 : ${url2}
EOF
"""
stub:
    def prefix = task.ext.prefix?:"${meta.id}.dosage_sensivity"
"""
touch versions.yml
touch ${prefix}.hi.vcf.gz ${prefix}.hi.vcf.gz.tbi ${prefix}.hi.headers.txt  ${prefix}.hi.columns.txt 
touch ${prefix}.ti.vcf.gz ${prefix}.ti.vcf.gz.tbi ${prefix}.ti.headers.txt  ${prefix}.ti.columns.txt 
"""
}
