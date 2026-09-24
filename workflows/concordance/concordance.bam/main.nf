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
include { runOnComplete                          } from '../../../modules/utils/functions.nf'
include { isBlank                                } from '../../../modules/utils/functions.nf'
include { parseBoolean                           } from '../../../modules/utils/functions.nf'
include { jvarkitJar                             } from '../../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                  } from '../../../subworkflows/samtools/prepare.one.ref2'
include { BEDTOOLS_MAKEWINDOWS                   } from '../../../modules/bedtools/makewindows'
include { BCFTOOLS_MERGE                         } from '../../../modules/bcftools/merge3'
include { BCFTOOLS_CONCAT_NAIVE                  } from '../../../modules/bcftools/concat.naive'
include { BED_CLUSTER                            } from '../../../modules/jvarkit/bedcluster'
include { READ_SAMPLESHEET as SAMPLESHEET_TRUTH  } from '../../../subworkflows/nf/read_samplesheet'
include { READ_SAMPLESHEET as SAMPLESHEET_CALL   } from '../../../subworkflows/nf/read_samplesheet'
include { META_TO_BAMS  as TRUTH_TO_BAMS         } from '../../../subworkflows/samtools/meta2bams1'
include { META_TO_BAMS  as CALL_TO_BAMS          } from '../../../subworkflows/samtools/meta2bams1'
include { GATK_GENOTYPE_VCF                      } from '../../../modules/gatk/genotypevcf'

workflow {
	versions = channel.empty()
    _multiqc = channel.empty()
    metadata = [
		id:"concordance"
		]


	if(params.fasta==null) {
		exit(-1,"undefined --fasta");
		}
	
    if(params.gnomad==null) {
		exit(-1,"undefined --gnomad");
		}
	if(params.truth_bams==null) {
		exit(-1,"undefined --truth_bams");
		}
    if(params.call_bams==null) {
		exit(-1,"undefined --call_bams");
		}

	gnomad_ch = [
		[id:"gnomad"],
		file("${params.gnomad}",checkIfExists:true),
		file("${params.gnomad}.tbi",checkIfExists:true)
		]
  

   PREPARE_ONE_REFERENCE(
   		metadata.plus(
			with_bed :false,
			with_scatter:  isBlank(params.bed)
			),
   		channel.of("${params.fasta}")
			.map{f->file(f,checkIfExists:true)}
			.map{f->[[id:f.baseName],file(f)]}
   		)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

	if(isBlank(params.bed)) {
		input_bed_ch = PREPARE_ONE_REFERENCE.out.bed2fai
	} else {
		input_bed_ch = [[id:"user_bed"],file("${params.bed}")]
		}
	
    BEDTOOLS_MAKEWINDOWS(input_bed_ch)
    versions = versions.mix(BEDTOOLS_MAKEWINDOWS.out.versions)

    BED_CLUSTER(
        PREPARE_ONE_REFERENCE.out.dict,
        BEDTOOLS_MAKEWINDOWS.out.bed
        )
    versions = versions.mix(BED_CLUSTER.out.versions)
    bed_ch = BED_CLUSTER.out.bed
        .map{_meta,bed->bed}
        .map{t->(t instanceof List)?t:[t]}
        .flatMap()
        .map{bed->[[id:bed.baseName],bed]}

	SAMPLESHEET_TRUTH(
			[arg_name:"truth_bams"],
			"${params.truth_bams}"
			)
	versions = versions.mix(SAMPLESHEET_TRUTH.out.versions)

	TRUTH_TO_BAMS(
			metadata ,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			SAMPLESHEET_TRUTH.out.samplesheet
			)
	versions = versions.mix(TRUTH_TO_BAMS.out.versions)

	bams_ch = TRUTH_TO_BAMS.out.bams

	dispatch1_ch = bed_ch.combine(bams_ch)
		.multiMap{meta1,bed,meta2,bam,bai->
			bam: [meta2.plus(bed_id:meta1.id),bam,bai]
			bed: [meta1,bed]
		}

	  GENOTYPE_TRUTH(
   		PREPARE_ONE_REFERENCE.out.fasta,
   		PREPARE_ONE_REFERENCE.out.fai,
   		PREPARE_ONE_REFERENCE.out.dict,
   		dispatch1_ch.bed,
        gnomad_ch,
   		dispatch1_ch.bam
   		)
	versions = versions.mix(GENOTYPE_TRUTH.out.versions)

	BCFTOOLS_MERGE(
		GENOTYPE_TRUTH.out.vcf
			.map{meta,vcf,tbi->[[id:meta.bed_id],[vcf,tbi]]}
			.groupTuple()
			.map{meta,a->[meta,a.flatten().sort()]}
		)
	versions = versions.mix(BCFTOOLS_MERGE.out.versions)

	BCFTOOLS_CONCAT_NAIVE(
		BCFTOOLS_MERGE.out.vcf
			.flatMap{_meta,vcf,tbi->[vcf,tbi]}
			.collect()
			.map{f->[[id:"truth"],f.sort()]}
		)
	versions = versions.mix(BCFTOOLS_CONCAT_NAIVE.out.versions)

	SAMPLESHEET_CALL(
			[arg_name:"truth_bams"],
			"${params.truth_bams}"
			)
	versions = versions.mix(SAMPLESHEET_CALL.out.versions)

	CALL_TO_BAMS(
			metadata ,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			SAMPLESHEET_CALL.out.samplesheet
			)
	versions = versions.mix(CALL_TO_BAMS.out.versions)

	GATK_GENOTYPE_VCF(
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		[[id:"nodbsnp"],[],[]],
		BCFTOOLS_CONCAT_NAIVE.out.vcf,
		CALL_TO_BAMS.out.bams.map{meta,bam,bai->[meta,[bam,bai]]}
		)
	versions = versions.mix(GATK_GENOTYPE_VCF.out.versions)

	CONCORDANCE(
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		BCFTOOLS_CONCAT_NAIVE.out.vcf,
		GATK_GENOTYPE_VCF.out.vcf
		)
	versions = versions.mix(CONCORDANCE.out.versions)

    MERGE_CONCORDANCES( 
		CONCORDANCE.out.concordance
			.map{_meta,f->f}
			.collect()
			.map{files->[metadata,files.sort()]}
		)
	versions = versions.mix(MERGE_CONCORDANCES.out.versions)




	runOnComplete(workflow)
}





process GENOTYPE_TRUTH {
tag "${meta.id} ${bed.name}"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(dict)
	tuple val(meta4),path(bed)
    tuple val(meta5),path(gnomad),path(gnomad_tbi)
	tuple val(meta ),path(bam),path(bai)
output:
	tuple val(meta),path("*.bcf"),path("*.bcf.csi"),emit:vcf
	path("versions.yml"),emit:versions
script:
   def jvm = task.ext.jvm?:"-XX:-UsePerfData -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP -DGATK_STACKTRACE_ON_USER_EXCEPTION=true"
   def max_af = (task.ext.max_af?:0.01) as double
   def prefix = task.ext.prefix ?:"${meta.id}.${meta4.id}"
"""
set -x
mkdir -p TMP/isec1 TMP/isec2

gatk --java-options "${jvm}" HaplotypeCaller \\
    -L "${bed}" \\
    -R "${fasta}" \\
    -I "${bam}" \\
    -O "TMP/jeter.vcf.gz" \\

## supprime -i 'INFO/DP>=4 && INFO/DP<=100 && INFO/MQ>=55 && FORMAT/GQ>=90'

# select good one
bcftools view --threads ${task.cpus} -m 2 -M 2 --type snps -O z -o TMP/jeter2.bcf TMP/jeter.vcf.gz
bcftools index --threads ${task.cpus}  -f TMP/jeter2.bcf

mv TMP/jeter2.bcf  TMP/jeter.bcf
mv TMP/jeter2.bcf.csi  TMP/jeter.bcf.csi

bcftools query -f '.' TMP/jeter.bcf |wc -l 1>&2
rm -f TMP/jeter.vcf.gz TMP/jeter.vcf.gz.tbi

#find frequent gnomad
bcftools query -f '%CHROM\t%POS0\t%END\\n'  TMP/jeter.bcf > TMP/jeter.bed

if test ! -s TMP/jeter.bed
then
	echo 'chr22\t0\t1' > TMP/jeter.bed
fi

bcftools isec \\
	--regions-file TMP/jeter.bed \\
	-c none \\
	"${gnomad}" \\
	"TMP/jeter.bcf" \\
	-O b \\
	--write-index \\
	-p TMP/isec1 -n =2 -w 1

bcftools view -O b  --write-index -i 'INFO/AF_nfe >= ${max_af }'  TMP/isec1/0000.bcf -o TMP/bad_gnomad.bcf
rm  TMP/isec1/0000.bcf  TMP/isec1/0000.bcf.csi

#remove frequent gnomad
bcftools isec -c none  \\
	"TMP/jeter.bcf" \\
	TMP/bad_gnomad.bcf  \\
	-O b \\
	-p TMP/isec2 \\
	-n ~10 -w 1

bcftools index -f  TMP/isec2/0000.bcf
mv TMP/isec2/0000.bcf  TMP/jeter.bcf
mv TMP/isec2/0000.bcf.csi  TMP/jeter.bcf.csi
bcftools query -f '.' TMP/jeter.bcf |wc -l 1>&2



mv TMP/jeter.bcf ${prefix}.bcf
mv TMP/jeter.bcf.csi ${prefix}.bcf.csi
touch versions.yml 
"""

stub:
   def prefix = task.ext.prefix ?:"${meta.id}.${meta4.id}"
"""
touch versions.yml ${prefix}.bcf ${prefix}.bcf.csi
"""
}


process CONCORDANCE {
tag "${meta.id}"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(dict)
    tuple val(meta6),path(truth_vcf),path(truth_vcf_tbi)
    tuple val(meta ),path(call_vcf),path(tbi)
output:
    tuple val(meta),path("*.txt.gz"),emit:concordance
    tuple val(meta),path("*.vcf.gz"),path("*.vcf.gz.tbi"),optional:true,emit:vcf
    path("versions.yml"),emit:versions
script:
  def prefix = task.ext.prefix?:"${meta.id}"
  def jvm = task.ext.jvm?:" -Djava.io.tmpdir=TMP"
  def keep_vcf = parseBoolean(task.ext.keep_vcf?:false)
  def min_depth = task.ext.min_depth?:2
"""
mkdir -p TMP/isec1  TMP/isec2
set -x


bcftools isec \\
    --threads "${task.cpus}" \\
    -c none \\
   "${call_vcf}" \\
    "${truth_vcf}" -O z  -p TMP/isec1 -n =2 -w 1

find TMP/isec1 -type f 1>&2
head TMP/isec1/sites.txt 1>&2

cat << 'EOF' > TMP/jeter.code
if(!variant.getContig().matches("(chr)?[0-9]+")) return false;
//if(variant.isFiltered()) return false;

for(Genotype g : variant.getGenotypes()) {
    /*
	if(g.isFiltered()) return false;
    if(!g.isHet()) return false;
    if(!g.hasAD()) return false;
    final int[] ad = g.getAD();
    if(ad.length!=2) return false;
    if(ad[0]< ${min_depth} || ad[1]< ${min_depth}) return false;
	*/
	}
return true;
EOF

bcftools view  --apply-filters 'PASS,.' -m2 -M2 --types snps -Ov  TMP/isec1/0000.vcf.gz |\\
   java ${jvm} -jar ${jvarkitJar()} vcffilterjdk -f TMP/jeter.code  |\\
   bcftools view -O b -o TMP/jeter2.bcf


bcftools index --threads "${task.cpus}"  -f  TMP/jeter2.bcf
bcftools index --stats TMP/jeter2.bcf 1>&2


bcftools isec \\
    --threads "${task.cpus}" \\
    --write-index \\
    -c none \\
    TMP/jeter2.bcf "${truth_vcf}"\\
    -O b  -p TMP/isec2 -n =2 -w 2

find TMP/isec2 -type f  1>&2
head TMP/isec2/sites.txt 1>&2

bcftools gtcheck -u GT -g TMP/jeter2.bcf  TMP/isec2/0001.bcf |\
	grep  '^DCv2' | cut -f2- |\\
	awk '{printf("%s\t%f\\n",\$0,(int(\$5)==0?-1:(int(\$6)/(1.0*int(\$5)))));}'  |\
	LC_ALL=C sort -T TMP -t '\t' -k7,7gr |\\
	awk -F '\t' '{printf("%s\t%s\\n",\$0,(NR==1 && \$7*1.0 > 0.0?"best":"."));}' |gzip > ${prefix}.concordance.txt.gz

if ${keep_vcf}
then
    bcftools merge --threads "${task.cpus}" --force-samples -O z -o TMP/merge.vcf.gz TMP/jeter2.bcf  TMP/isec2/0001.bcf
    bcftools index --threads "${task.cpus}" -t -f  TMP/merge.vcf.gz
    mv TMP/merge.vcf.gz ${prefix}.merge.truth.call.vcf.gz
    mv TMP/merge.vcf.gz.tbi ${prefix}.merge.truth.call.vcf.gz.tbi
fi

touch versions.yml
"""
}



process PLOT_CONCORDANCE {
label "process_single"
tag "${meta.id} ${meta.sample}"
conda "${moduleDir}/../../../conda/bioinfo.02.yml"
afterScript "rm -rf TMP"
input:
        tuple val(meta),path(metrics)
		
output:
        tuple val(meta),path("*.pdf"),emit:pdf
		path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}.${meta.sample}.concordances"
	def treshold = (task.ext.treshold?:0.7) as double
"""
cat << '__EOF__' | R --vanilla --no-save
table <- read.table("${metrics}",sep="\t",header=FALSE,stringsAsFactors=FALSE);
colnames(table) <-c("S1","S2","x1","x2","x3","GT_ALT","CONCORDANCE","x5")

maxc = max(table\$CONCORDANCE)

pdf(paste0(((1.0-maxc)*100.0),"${prefix}.pdf"));
plot(
        x = table\$GT_ALT,
        y = table\$CONCORDANCE,
        xlab="Number_of_matching_genotypes",
        ylab="Concordance",
        ylim=c(0,1.0),
        main="Concordances ${meta.id}",
        sub=""
        );


best <- table[table\$CONCORDANCE == maxc | table\$CONCORDANCE > ${treshold},]
text(x = best\$GT_ALT, y= best\$CONCORDANCE, labels = best\$S1 , pos = 2 , cex = 0.5 , col= "green") 

abline(h=${treshold},col="blue")
dev.off();
__EOF__

touch versions.yml
"""
stub:
	def prefix = task.ext.prefix?:"${meta.id}.${meta.sample}.concordances"
"""
touch versions.yml ${prefix}.pdf
"""
}



process MERGE_CONCORDANCES {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
input:
	tuple val(meta),path("DATA/??.txt")
output:
	tuple val(meta),path("*.tsv.gz"),emit:table
	path("versions.yml"),emit:versions
script:
	def prefix= task.ext.prefix?:"${meta.id}.concordance"
"""
mkdir -p TMP
echo -e 'Query_Sample\tGenotyped_Sample\tDiscordance\tAverage_-log_P(HWE)\tNumber_of_sites_compared\tNumber_of_matching_genotypes\tfraction\tbest' |gzip > ${prefix}.tsv.gz
find DATA -name "*.txt" -exec gunzip -c '{}' ';'  | LC_ALL=C sort -S ${task.memory.kilo} -T TMP -t '\t' -k7,7gr -k6,6nr | gzip --best >> ${prefix}.tsv.gz
touch versions.yml
"""
stub:
	def prefix= task.ext.prefix?:"${meta.id}.concordance"
"""
touch versions.yml ${prefix}.tsv.gz
"""
}



process PLOT_INDEX_STATS {
label "process_single"
tag "${meta.id}"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"

input:
	tuple val(meta),path(tsv)
output:
	tuple val(meta),path("*.pdf"),emit:pdf
	path("versions.yml"),emit:versions
script:
	def _prefix= task.ext.prefix?:"${meta.id}.plot"
"""
touch versions.yml
mkdir -p TMP

cat << '__EOF__' > TMP/jeter.R
# Load the TSV file (no header)
tsv <- read.table("${tsv}", sep="\t", header=FALSE,col.names=c("chromosome", "chromosome_length", "count"))

tsv\$count <- as.numeric(tsv\$count)
tsv\$chromosome_length <- as.numeric(tsv\$chromosome_length)

pdf("contig.vs.count.pdf")
boxplot(count ~ chromosome, data=tsv,
		main="Counts Variants per Chromosome",
		sub = "Truth",
        xlab="Chromosome", ylab="Count", las=2)
dev.off()

pdf("contig.vs.count.norm.pdf")
boxplot(I(count/chromosome_length) ~ chromosome, data=tsv,
        main="Normalized Count (Count / Chromosome Length) per Chromosome",
		sub = "Truth",
        xlab="Chromosome", ylab="Count / Chromosome Length", las=2)
dev.off()
__EOF__

R --vanilla <  TMP/jeter.R
touch versions.yml 
"""

stub:
	def _prefix= task.ext.prefix?:"${meta.id}.plot"
"""
touch versions.yml 
"""
}
