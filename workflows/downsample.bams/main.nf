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
nextflow.enable.dsl=2


include { parseBoolean                       } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE              } from '../../subworkflows/samtools/prepare.one.ref2'
include { MULTIQC                            } from '../../subworkflows/multiqc'
include { runOnComplete                      } from '../../modules/utils/functions.nf'
include { MOSDEPTH as MOSDEPTH1              } from '../../modules/mosdepth'
include { MOSDEPTH as MOSDEPTH2              } from '../../modules/mosdepth'
include { BEDTOOLS_INTERSECT                 } from '../../modules/bedtools/intersect'
include { SAMTOOLS_VIEW                      } from '../../modules/samtools/view'
include { META_TO_BAMS                       } from '../../subworkflows/samtools/meta2bams2'
include { READ_SAMPLESHEET                   } from '../../subworkflows/nf/read_samplesheet'
include { SCATTER_TO_BED as FASTA_SCATTER    } from '../../subworkflows/gatk/scatterintervals2bed'

workflow {
		if(params.samplesheet==null) {
			exit(-1, "--samplesheet not defined");
			}
		if(params.fasta==null) {
			exit(-1,"--fasta not defined");
			}

        versions = channel.empty()
        multiqc  = channel.empty()
		metadata = [id:"downsample.bam"]

	   PREPARE_ONE_REFERENCE(
			metadata.plus(
				with_bed :false,
				with_scatter: false
				),
			channel.of("${params.fasta}")
				.map{f->file(f,checkIfExists:true)}
				.map{f->[[id:f.baseName],file(f)]}
   			)
		versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

		each_depths = channel.of(params.depths.split("[,]"))
			.flatMap()
			.map{T->(T as int)}
			.unique()
			.filter{n->n>0}
		

		READ_SAMPLESHEET(
			[arg_name:"samplesheet"],
			params.samplesheet
			)
		versions = versions.mix(READ_SAMPLESHEET.out.versions)
  		
  		META_TO_BAMS(
  			metadata ,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
  			READ_SAMPLESHEET.out.samplesheet
  			)
  		versions = versions.mix(META_TO_BAMS.out.versions)

	    bams_ch = META_TO_BAMS.out.bams

		/* check no duplicate */
		bams_ch.map{meta,bam,_bai,_fasta,_fai,_dict->[meta.id,bam]}
				.groupTuple()
				.filter{_meta,array->array.size()>1}
				.subscribe{meta,array->exit(-1,"duplicate sample ${meta.id}: ${array}")}

		/* distinct references */
		dispatch_refs = bams_ch.map{meta,_bam,_bai,fasta,fai,dict->[[id:meta.fasta_id,fasta_id:meta.fasta_id],[fasta,fai,dict]]}
			.groupTuple()
			.map{meta,array->[meta,array.sort()[0]]}
			.map{meta,array->[meta,array[0],array[1],array[2]]}
			.multiMap{meta,fasta_f,fai_f,dict_f->
				fasta: [meta,fasta_f]
				fai: [meta,fai_f]
				dict: [meta, dict_f]
			}

		/** convert fasta to bed of non -NNNN intervals */
		FASTA_SCATTER(
			metadata,
			dispatch_refs.fasta,
			dispatch_refs.fai,
			dispatch_refs.dict
			)
		versions = versions.mix(FASTA_SCATTER.out.versions)

		/* convert fasta to bed of non -NNNN intervals */
		dispatch1 = bams_ch
			.combine(FASTA_SCATTER.out.bed)
			.filter{meta1,_bam,_bai,_fasta,_fai,_dict,meta2,_bed->meta1.fasta_id==meta2.fasta_id}
			.multiMap{meta1,bam,bai,fasta_f,fai_f,_dict_f,meta2,bed->
				fasta: [meta2,fasta_f]
				fai  : [meta2,fai_f]
				bed  : [meta2,bed]
				bam  : [meta1,bam,bai]
				}

		/* invoke mosdepth for each bed */
		MOSDEPTH1(
			dispatch1.fasta,
			dispatch1.fai,
			dispatch1.bed,
			dispatch1.bam
			)
		versions = versions.mix(MOSDEPTH1.out.versions)
		
		dispatch2 = MOSDEPTH1.out.summary_txt
			.join(bams_ch)
			.splitCsv(sep:'\t',header:true)
			.combine(each_depths)
			.filter{_meta,row,_bam,_bai,_fasta,_fai,_dict,_dp->row.chrom.contains("22") && row.chrom.endsWith("_region") && !row.chrom.startsWith("total")}
			.multiMap{meta,row,bam,bai,fasta,fai,_dict,dp->
				fasta : [[id:meta.fasta_id],fasta]
				fai   : [[id:meta.fasta_id],fai]
				bam   : [meta.plus(mosdepth:row.mean,expect_depth:dp,contig:"${row.chrom.replaceAll("_region\$","")}"),bam,bai]
				}


		DOWNSAMPLE(
			dispatch2.fasta,
			dispatch2.fai,
			dispatch2.bam
			)
		versions = versions.mix(DOWNSAMPLE.out.versions)
		DOWNSAMPLE.out.R1.mix(DOWNSAMPLE.out.R2).view()
		/*
		if(parseBoolean(params.with_multiqc)) {
			MULTIQC(
					hash_ref.plus("id":"downsample"),
					META_TO_PED.out.sample2collection,
					versions,
					[[id:"no_mqc_config"],[]],
					multiqc
					)
			}*/
	
		runOnComplete(workflow)
		}

process DOWNSAMPLE {
tag "${meta.id} ${meta.contig} ${meta.mosdepth}->${meta.expect_depth}"
label "process_single"
conda "${moduleDir}/../../conda/samtools.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta), path(bam),path(bai)
output:
	tuple val(meta),path("*.R1.fq.gz"),emit:R1
	tuple val(meta),path("*.R2.fq.gz"),emit:R2
	path("versions.yml"),emit:versions
script:
	def prefix=task.ext.prefix?:"${meta.id}.${meta.contig}.DP${meta.expect_depth}"
	def mapq = task.ext.mapq?:1
	def rseed = task.ext.rseed?:0
	def mosdepth = java.lang.Math.max((meta.mosdepth as double),1E-6)
	def frac = (meta.expect_depth as double)/mosdepth
"""
hostname 1>&2
mkdir -p TMP


samtools view  \\
		--fast \\
		--threads ${task.cpus} \\
		--reference "${fasta}" \\
		-e 'flag.paired && !flag.unmap && !flag.munmap && rnext == rname' \\
		-F 3844 \\
		-q ${mapq} \\
		-M \\
		-O BAM \\
		-o TMP/jeter.bam \\
		"${bam}" \\
		"${meta.contig}"

# collate
samtools collate \\
	-f \\
	--threads ${task.cpus} \\
	--reference "${fasta}" \\
	-O \\
	-u \\
	--no-PG \\
	TMP/jeter.bam \\
	TMP/tmp.collate |\\
	samtools fastq \\
			-n \\
			--threads 1 \\
			-1 TMP/jeter.paired.R1.fq.gz \\
			-2 TMP/jeter.paired.R2.fq.gz \\
			-s TMP/jeter.singleton.fq.gz \\
			-0 TMP/jeter.other.fq.gz


if ${frac > 0.0 && frac < 1.0}
then

	paste <(gunzip -c TMP/jeter.paired.R1.fq.gz | paste - - - -) \\
		<(gunzip -c TMP/jeter.paired.R2.fq.gz | paste - - - -) |\\
		awk -F '\t' 'BEGIN{srand(${rseed});OFS="\t";} {if(rand()< ${frac}) print;}' |\\
		gzip > TMP/jeter.interleaved.fq.gz

	gunzip -c  TMP/jeter.interleaved.fq.gz | cut -f1,2,3,4 | tr "\t" "\\n" | gzip --best > TMP/jeter.paired.R1.fq.gz
	gunzip -c  TMP/jeter.interleaved.fq.gz | cut -f5,6,7,8 | tr "\t" "\\n" | gzip --best > TMP/jeter.paired.R2.fq.gz

fi

mv -v TMP/jeter.paired.R1.fq.gz  "${prefix}.R1.fq.gz"
mv -v TMP/jeter.paired.R2.fq.gz  "${prefix}.R2.fq.gz"

cat << EOF > versions.yml
"${task.process}":
    samtools:\$(samtools  --version | head -n 1| cut -d ' ' -f2)
EOF
"""
}




process GENOTYPE_CONCORDANCE {
   tag "${meta.id} N=${vcf.name}"
   conda "${moduleDir}/../../conda/bioinfo.02.yml"
   afterScript "rm -rf TMP"
   input:
        tuple val(meta),path(vcf),path(tbi),path(bed)
   output:
		tuple val(meta),path("*.concordances.txt"),emit:output
		tuple val(meta),path("*.GQ.pdf"),emit:pdf
        path("versions.yml"),emit:versions
   script:
	def jvm= task.ext.jvm?:"-Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP"
   """
   hostname 1>&2
   set -o pipefail
   mkdir -p TMP

   bcftools query -l "${vcf}" | grep -v -x '${meta.id}' | while read S
   do

   gatk --java-options "${jvm}" GenotypeConcordance \\
	--TRUTH_VCF "${vcf}" \\
	--TRUTH_SAMPLE "${meta.id}" \\
	--CALL_VCF "${vcf}" \\
	--CALL_SAMPLE "\${S}" \\
	--O "\${S}"

    grep -E '^(SNP|INDEL)' "\${S}.genotype_concordance_summary_metrics"  |\\
	cut -f 1,13 |\\
	awk -vS=\$S '{printf("%s\t%s\\n", gsub(/.*\\.DP[0]*/,"\\\\1",S) ,\$0);}' >> TMP/concordances.txt
   done


   bcftools query -l "${vcf}" | while read S
   do
      bcftools view -O u --samples "\${S}" "${vcf}" |\\
		bcftools query -f '[%GQ\\n]' | sed 's/^\\.\$/-1/' | LC_ALL=C sort -n >> "TMP/\${S}.dist"
   done


echo -n "filenames <-c(" > TMP/jeter.R

find TMP -type f -name "*.dist" | sort | awk '{printf("\\"%s\\"\\n",\$0);}' |paste -s -d, >> TMP/jeter.R

cat << '__EOF__' >> TMP/jeter.R
)
n <- 1
colors <- rainbow(length(filenames),alpha=0.8)
pdf("${meta.id}.GQ.pdf")
list1 <- list()
list2 <- c()
maxy <- 1E-6

for(filename in filenames) {
        X <- data.frame(table(scan(filename, comment.char = ".")))
	maxy <- max(maxy, max(X\$Freq))
}

for(filename in filenames) {
	T1 <- table(scan(filename, comment.char = "."))
	X <- data.frame(T1)
	list2 <- append(list2,gsub("${meta.id}.DP","",gsub(".dist","",basename(filename))))

	if(n==1) {
		plot(x=as.integer(as.character(X\$Var1)),y=X\$Freq,type='l',main="${meta.id} : density of Genotype Quality",xlab="Genotype Quality",ylab="Count",col=colors[n],ylim=c(0,maxy),xlim=c(0,100))
	} else	{		
		lines(x=as.integer(as.character(X\$Var1)),y=X\$Freq,col=colors[n],ylim=c(0,maxy),xlim=c(0,100))
		}
	n <- n+1
}

legend("top", legend=list2,text.col=colors)
dev.off()
__EOF__

R --vanilla < TMP/jeter.R
mv TMP/concordances.txt "${meta.id}.concordances.txt"
###############################################################################
touch versions.yml
"""
stub:
"""
touch versions.yml ${meta.id}.concordances.txt ${meta.id}.GQ.pdf
"""
}

process PLOT {
   label "process_single"
   conda "${moduleDir}/../../conda/bioinfo.01.yml"
   afterScript "rm -rf TMP"
input:
	tuple val(meta),path("FILES/*")
output:
	tuple val(meta),path("concordance.pdf"),emit:pdf
	path("versions.yml"),emit:versions
script:
"""
hostname 1>&2
mkdir -p TMP

find FILES/ -name "*.txt" -exec cat '{}' ';' > TMP/jeter.tsv
test -s TMP/jeter.tsv

cat << '__EOF__' > TMP/jeter.R

T1 <- read.table("TMP/jeter.tsv",sep="\t",header=FALSE)
depths <- sort(as.integer(unique(T1\$V1)), decreasing = TRUE)
types <- unique(T1\$V2)

list1 <- list()
list2 <- c()
list3 <- c()

for(type in types) {
for(depth in depths) {

	T2 <-T1[as.integer(T1\$V1)==depth & T1\$V2==type,]\$V3
	list1[[length(list1)+1]] <- as.double(T2)
	list2 <- append(list2,depth)
	list3 <- append(list3,ifelse(type=="SNP","blue","yellow"))
}
}


pdf("TMP/concordance.pdf")

boxplot(list1,names=list2,main="concordance",xlab="depth",ylab="type",col=list3,las=2)

legend("topright",legend=c("SNP","INDEL"),fill=c("blue","yellow"))

dev.off()

__EOF__

R --vanilla < TMP/jeter.R

mv TMP/concordance.pdf ./
touch versions.yml
"""

stub:
"""
touch versions.yml "concordance.pdf"
"""
}

