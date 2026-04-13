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
process CADD_APPLY {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"

input:
    tuple val(meta1),path(fasta)
    tuple val(meta2),path(fai)
    tuple val(meta3),path(dict)
    tuple val(meta4),path(cadd_tabix),path(cadd_tbi)
    tuple val(meta),path(vcf)
output:
    tuple val(meta),path("*.vcf.gz"),emit:vcf
    path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:"${meta.id}.cadd"
    def args1 = task.ext.args1?:""
    def TAG = task.ext.tag?:"CADD"
    def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g  -XX:-UsePerfData -Djava.io.tmpdir=TMP"
"""
mkdir -p TMP OUTPUT


export TMPDIR=\${PWD}/TMP

# get intervals for this VCF, remove chr prefix, sort and merge
bcftools query \\
    -f '%CHROM\t%POS0\t%END\\n' '${vcf}' |\\
    sed 's/^chr//' |\\
    LC_ALL=C sort -T TMP -t '\t' -S ${task.memory.kilo} -k1,1 -k2,2n |\\
    bedtools merge > TMP/intervals.bed

# check not empty
if test ! -s TMP/intervals.bed
then
    echo "chr22\t0\t1" > TMP/intervals.bed
fi

# create a SED file to convert the chromosomes
cut -f1 TMP/intervals.bed |\\
    sort | uniq |\\
    awk -F '\t' '{printf("%s\t%s\\n",\$1,\$1);}' |\\
    jvarkit  ${jvm} bedrenamechr -f "${dict}" --column 2 --convert SKIP  |\\
    awk -F '\t' '{printf("s|^%s\t|%s\t|\\n",\$1,\$2);}' > TMP/jeter.sed
    
# check not empty
if test ! -s  TMP/jeter.sed
then
    echo "s/^ / /" > TMP/intervals.bed
fi

tabix -h  \\
    --regions TMP/intervals.bed \\
    "${cadd_tabix}" |\\
    sed -f TMP/jeter.sed |\\
    bgzip > TMP/database.tsv.gz

tabix -c 1 -c '#' -b 2 -e 2 TMP/database.tsv.gz

rm TMP/intervals.bed

bcftools annotate ${args1} -c 'CHROM,POS,REF,ALT,${TAG}_RAWSCORE,${TAG}_PHRED' \\
    --threads ${task.cpus} \\
    -a TMP/database.tsv.gz \\
    -H '##INFO=<ID=${TAG}_RAWSCORE,Number=1,Type=Float,Description="Raw Score in CADD ${cadd_tabix}">' \\
    -H '##INFO=<ID=${TAG}_PHRED,Number=1,Type=Float,Description="Phred Score in CADD ${cadd_tabix}">' \\
    -O z -o  TMP/${prefix}.vcf.gz \\
    '${vcf}'

bcftools index \\
    --threads ${task.cpus} \\
    --tbi \\
    --force TMP/${prefix}.bcf

mv TMP/${prefix}.vcf.gz ./
mv TMP/${prefix}.vcf.gz.tbi ./

cat << END_VERSIONS > versions.yml
"${task.process}":
	bcftools: "\$(bcftools version | awk '(NR==1) {print \$NF;}')"
    "cadd" : "${cadd_tabix}"
END_VERSIONS
"""
stub:
    def prefix = task.ext.prefix?:"${meta.id}.cadd"
"""
touch versions.yml ${prefix}.vcf.gz ${prefix}.vcf.gz.tbi
"""
}
