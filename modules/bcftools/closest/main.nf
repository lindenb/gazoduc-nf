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
include { verify       } from "./../../../modules/utils/functions.nf"
include { isBlank      } from "./../../../modules/utils/functions.nf"

/**
 * apply bedtools closest and bctools annotate  
 */
process BCFTOOLS_CLOSEST {
    label "process_single"
    tag "${meta.id}"
    conda "${moduleDir}/../../../conda/bioinfo.01.yml"
    afterScript "rm -rf TMP"
    input:
        tuple val(meta1),path(fai) //for bedtools slop
        tuple val(meta2),path(bed)
        tuple val(meta ),path(vcf)
    output:
        tuple val(meta),path("*.vcf.gz"),emit:vcf
        path("versions.yml"),emit:versions
    script:
        def prefix = task.ext.prefix?:"${meta.id}.${meta2.id}.closest"
        def distance = (task.ext.distance?:-1) as int
        def args1 = task.ext.args1?:"-t all"
        def args2 = task.ext.args2?:""
        def args3 = task.ext.args3?:""
        def tag = task.ext.tag?:""
        def tag_modifier = task.ext.tag_modifier?:""
        verify(!isBlank(tag),"BCFTOOLS_CLOSEST : tag is blank")
        verify(distance>=0,"BCFTOOLS_CLOSEST: distance should be >= 0")
        def info = task.ext.info?:"##INFO=<ID=${tag},Number=.,Type=String,Description=\"distance to nearest item of ${bed.name} within ${distance} bp. Format jvarkit.info.bean=(distance|name)\">"
    """
    mkdir -p TMP
    set -x
    
    # reformat original BED
    ${bed.name.endsWith(".gz")?"gunzip -c":"cat"} "${bed}" |\\
        awk -F '\t' '{printf("%s\t%s\t%s\t%s\\n",\$1,\$2,\$3,(NF<4 || \$4==""?sprintf("%s_%s_%s",\$1,\$2,\$3):\$4));}' |\\
        sort -T TMP -S ${task.memory.kilo} -t '\t' -k1,1 -k2,2n |\\
        uniq > TMP/jeter2.bed

    head TMP/jeter2.bed 1>&2

    # extend by 'X' base to query the VCF by region
    cut -f1,2,3 TMP/jeter2.bed |\\
	bedtools slop -b ${distance} -g "${fai}" -i - |\\
        sort -T TMP -S ${task.memory.kilo} -t '\t' -k1,1 -k2,2n |\\
        bedtools merge > TMP/jeter3.bed

    head TMP/jeter3.bed 1>&2

    if ! test -s TMP/jeter3.bed
    then
        tail -1 "${fai}" | awk '\t' '{printf("%s\t0\t1\\n",\$1);}'  > TMP/jeter3.bed
    fi

    # extract VCF as BED, just keep variants in the extend bed
    bcftools query \\
            --targets-overlap 2 \\
            --targets-file TMP/jeter3.bed \\
            -f '%CHROM\t%POS0\t%END\t%CHROM\t%POS\t%REF\t%FIRST_ALT' '${vcf}' |\\
        sort -T TMP -S ${task.memory.kilo} -t '\t' -k1,1 -k2,2n |\\
        uniq > TMP/jeter1.bed

    
    #
    # chrom1 start1 end1 chrom1 pos1 ref1 alt1 chrom2 start2 end2 name2 distance
    #
    (bedtools closest ${args1} -d -a TMP/jeter1.bed -b TMP/jeter2.bed | head 1>&2 ) || true

    bedtools closest ${args1} -d -a TMP/jeter1.bed -b TMP/jeter2.bed |\\
        awk -F '\t' '(int(\$12) <= ${distance}) {printf("%s\t%s\t%s\t%s\t%s|%s\\n",\$4,\$5,\$6,\$7,\$12,\$11);}' |\\
        sort -T TMP -S ${task.memory.kilo} -t '\t' -k1,1 -k2,2n |\\
        bgzip  > TMP/annotation.tsv.gz
    
    (gunzip -c TMP/annotation.tsv.gz | head 1>&1) || true

    tabix -f -s 1 -b 2 -e 2 TMP/annotation.tsv.gz

cat << EOF > TMP/headers.txt
${info}
EOF

cat << EOF > TMP/columns.txt
CHROM
POS
REF
ALT
${tag}${tag_modifier?" ${tag_modifier}":""}
EOF

	bcftools annotate \\
		--threads ${task.cpus} \\
		${args2} \\
		--annotations TMP/annotation.tsv.gz \\
		--header-lines TMP/headers.txt \\
        --columns-file TMP/columns.txt \\
        --pair-logic some \\
		-O u '${vcf}' |\\
		bcftools view ${args3} -O z -o TMP/jeter.vcf.gz

	mv  TMP/jeter.vcf.gz ${prefix}.vcf.gz


cat << END_VERSIONS > versions.yml
"${task.process}":
	bcftools: "\$(bcftools version | awk '(NR==1) {print \$NF;}')"
END_VERSIONS
"""
stub:
    def prefix = task.ext.prefix?:"${meta.id}.${meta2.id}.annot"
"""
touch versions.yml ${prefix}.vcf.gz
"""
}
