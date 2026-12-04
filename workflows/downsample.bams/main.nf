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
include { runOnComplete                      } from '../../modules/utils/functions.nf'
include { MOSDEPTH as MOSDEPTH1              } from '../../modules/mosdepth'
include { MOSDEPTH as MOSDEPTH2              } from '../../modules/mosdepth'
include { BEDTOOLS_INTERSECT                 } from '../../modules/bedtools/intersect'
include { SAMTOOLS_VIEW                      } from '../../modules/samtools/view'
include { META_TO_BAMS                       } from '../../subworkflows/samtools/meta2bams2'
include { READ_SAMPLESHEET                   } from '../../subworkflows/nf/read_samplesheet'
include { SCATTER_TO_BED as FASTA_SCATTER    } from '../../subworkflows/gatk/scatterintervals2bed'
include { MD5SUM                             } from '../../modules/utils/md5sum'
include { FASTQC                             } from '../../modules/fastqc'
include { MULTIQC                            } from '../../modules/multiqc'
include { COMPILE_VERSIONS                   } from '../../modules/versions'
include { DOWNSAMPLE_BAM_TO_COVERAGE         } from '../../modules/jvarkit/downsamplebam2cov'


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

		AUTOSOMAL_BED(FASTA_SCATTER.out.bed)
		versions = versions.mix(AUTOSOMAL_BED.out.versions)


		if(params.method=="jvarkit") {
			dispatch1 = bams_ch
					.combine(each_depths)
					.multiMap{meta,bam,bai,fasta_f,fai_f,dict_f,dp->
					fasta: [meta,fasta_f]
					fai: [meta,fai_f]
					dict: [meta, dict_f]
					bam : [meta.plus(mosdepth:dp,expect_depth:dp), bam,bai]
				}


			DOWNSAMPLE_BAM_TO_COVERAGE(
				dispatch1.fasta,
				dispatch1.fai,
				dispatch1.dict,
				dispatch1.bam
				)
			versions = versions.mix(DOWNSAMPLE_BAM_TO_COVERAGE.out.versions)

			fastqs_ch = DOWNSAMPLE_BAM_TO_COVERAGE.out.R1.join(DOWNSAMPLE_BAM_TO_COVERAGE.out.R2)
			downbam_ch = DOWNSAMPLE_BAM_TO_COVERAGE.out.bam.mix(DOWNSAMPLE_BAM_TO_COVERAGE.out.cram)
			mosdepth_ch = channel.empty()
			}
		else if(params.method=="mosdepth") {

			/* convert fasta to bed of non -NNNN intervals */
			dispatch1 = bams_ch
				.combine(AUTOSOMAL_BED.out.bed)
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
			
			mosdepth_ch= MOSDEPTH1.out.summary_txt
				.splitCsv(sep:'\t',header:true)
				.filter{_meta,row->row.chrom=="total_region"}
				.map{meta,row->[meta,row.mean]}

			dispatch2 = mosdepth_ch
				.join(bams_ch)
				.combine(each_depths)
				.combine(FASTA_SCATTER.out.bed)
				.filter{meta,_mediandp,_bam,_bai,_fasta,_fai,_dict,_dp,meta2,_bed->meta.fasta_id==meta2.fasta_id}
				.multiMap{meta1,mediandp,bam,bai,fasta,fai,_dict,dp,meta2,bed->
					fasta : [[id:meta1.fasta_id],fasta]
					fai   : [[id:meta1.fasta_id],fai]
					bed   : [meta2,bed]
					bam   : [meta1.plus(mosdepth:mediandp,expect_depth:dp),bam,bai]
					}


			DOWNSAMPLE(
				dispatch2.fasta,
				dispatch2.fai,
				dispatch2.bed,
				dispatch2.bam
				)
			versions = versions.mix(DOWNSAMPLE.out.versions)
			multiqc = multiqc.mix(DOWNSAMPLE.out.stats)
			
			fastqs_ch = DOWNSAMPLE.out.fastqs
			downbam_ch = DOWNSAMPLE.out.bam
			}
		else  {
			exit(-1,"unknown method '${params.method}'")
			}



		MD5SUM(fastqs_ch.flatMap{meta,R1,R2->[[meta,R1],[meta,R2]]}
				.mix(downbam_ch.map{meta,bam,_bai->[meta,bam]})
			)
		versions = versions.mix(MD5SUM.out.versions)

		if(parseBoolean(params.with_fastqc)) {
			FASTQC(fastqs_ch.map{meta,R1,R2->[meta,[R1,R2]]})
			versions = versions.mix(FASTQC.out.versions)

			multiqc  = multiqc.mix(
				FASTQC.out.zip
					.flatMap{_meta,zips->zips}
					.map{zip->[[id:zip.name],zip]}
				)
			}

		samplesheet1_ch = fastqs_ch
				.map{meta,R1,R2->[meta,"${meta.id},${params.outdir}/DP${meta.expect_depth}/${meta.id}/${params.prefix}${R1.name},${params.outdir}/DP${meta.expect_depth}/${meta.id}/${params.prefix}${R2.name}\n"]}
				.collectFile{meta,line->["fastq.DP${meta.expect_depth}.csv",line]}
				.map{f->[[id:f.name,header:"sample,R1,R2"],f]}

		samplesheet2_ch = downbam_ch
				.map{meta,bam,bai->[meta,"${meta.id},${params.outdir}/DP${meta.expect_depth}/${meta.id}/${params.prefix}${bam.name},${params.outdir}/DP${meta.expect_depth}/${meta.id}/${params.prefix}${bai.name}\n"]}
				.collectFile{meta,line->["bam.DP${meta.expect_depth}.csv",line]}
				.map{f->[[id:f.name,header:"sample,bam,bai"],f]}



		MAKE_SAMPLESHEET(
			samplesheet1_ch.mix(samplesheet2_ch)
			)
		
		dispatch3 = downbam_ch
			.combine(
				AUTOSOMAL_BED.out.bed
					.join(dispatch_refs.fasta)
					.join(dispatch_refs.fai)
				)
			.filter{meta1,_bam,_bai,meta2,_bed,_fasta,_fai->meta1.fasta_id==meta2.fasta_id}
			.multiMap{meta1,bam,bai,meta2,bed,fasta,fai->
				fasta: [meta2,fasta]
				fai: [meta2,fai]
				bed: [meta2,bed]
				bam: [meta1,bam,bai]
				}
		
		MOSDEPTH2(
			dispatch3.fasta,
			dispatch3.fai,
			dispatch3.bed,
			dispatch3.bam
			)
		versions = versions.mix(MOSDEPTH2.out.versions)
		
		multiqc  = multiqc
			.mix(MOSDEPTH2.out.global_txt)
			.mix(MOSDEPTH2.out.summary_txt)
			.mix(MOSDEPTH2.out.regions_txt)
			


		
		if(parseBoolean(params.with_multiqc)) {
			
			MAKE_BOXPLOT(
				MOSDEPTH2.out.summary_txt
					.splitCsv(sep:'\t',header:true)
					.filter{_meta,row->row.chrom=="total_region"}
					.map{meta,row->["DP.${meta.expect_depth}",(row.mean as double)]}
					.mix(mosdepth_ch.map{_meta,mean->["BEGIN",(mean as double)]})
					.groupTuple()
					.map{label,array->[label,array.sort()]}
					.map{label,array->"  ${label}: [${array.join(",")}]"}
					.collectFile(name:"boxplot.txt",newLine:true,sort:true)
					.map{f->[[id:f.name],f]}
				)
			multiqc  = multiqc.mix(MAKE_BOXPLOT.out.yaml)
			versions = versions.mix(MAKE_BOXPLOT.out.versions)

			COMPILE_VERSIONS(versions.collect().map{t->t.sort()})
			
			MULTIQC(
				[[id:"noconfig"],[]],
				multiqc
					.map{_meta,f->f}
					.mix(COMPILE_VERSIONS.out.multiqc)
					.collect()
					.map{files->[metadata,files.sort()]}
				)
			}
	
		runOnComplete(workflow)
		}


process AUTOSOMAL_BED {
tag "${meta.id}"
label "process_single"
input:
	tuple val(meta),path(bed)
output:
	tuple val(meta),path("*.bed"),emit:bed
	path("versions.yml"),emit:versions
script:
	def prefix=task.ext.prefix?:"${meta.id}.autosome"
	def regex = task.ext.regex?:"^(chr)?[0-9]+\$"
"""
awk -F '\t' '(\$1 ~ /${regex}/)' '${bed}' > "${prefix}.bed"
test -s "${prefix}.bed"

touch versions.yml
"""
}

process DOWNSAMPLE {
tag "${meta.id}  ${meta.mosdepth} -> ${meta.expect_depth}"
label "process_single"
conda "${moduleDir}/../../conda/samtools.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(bed)
	tuple val(meta), path(bam),path(bai)
output:
	tuple val(meta),path("*.cram"),path("*.crai"),optional:true,emit:bam
	tuple val(meta),path("*.R1.fq.gz"),path("*.R2.fq.gz"),optional:true,emit:fastqs
	tuple val(meta),path("*.stats.tsv"),optional:true,emit:stats
	path("versions.yml"),emit:versions
script:
	def prefix=task.ext.prefix?:"${meta.id}.downsample.DP${meta.expect_depth}"
	def mapq = task.ext.mapq?:1
	def rseed = task.ext.rseed?:0
	def mosdepth = java.lang.Math.max((meta.mosdepth as double),1E-6)
	def frac = (meta.expect_depth as double)/mosdepth
	def with_fastq = task.ext.with_fastq
	def keep_bam = (task.ext.keep_bam as boolean)
	def level = 9
"""
hostname 1>&2
mkdir -p TMP

samtools view  \\
	--threads ${task.cpus} \\
	--reference "${fasta}" \\
	-L "${bed}" \\
	-F 3844 \\
	${frac>0 && frac<1.0?"--subsample-seed ${rseed} --subsample ${frac}":""} \\
	-q ${mapq} \\
	-O BAM \\
	-o TMP/jeter.bam \\
	"${bam}"




if ${with_fastq}
then
	# collate
	samtools collate \\
			--reference "${fasta}" \\
			-f \\
			-l 0 \\
			--threads ${task.cpus} \\
			-o TMP/jeter2.bam \\
			--no-PG \\
			TMP/jeter.bam TMP/tmp.collate

	samtools stats  \\
		--threads ${task.cpus} \\
		-c 1,${(meta.expect_depth as int)+1},1 \\
		--threads ${task.cpus} \\
		--reference "${fasta}" \\
		--ref-seq "${fasta}" \\
		TMP/jeter2.bam > TMP/jeter.stats.txt

	samtools fastq \\
			-n \\
			-c ${level} \\
			--threads ${task.cpus} \\
			-1 TMP/${prefix}.paired.R1.fq.gz \\
			-2 TMP/${prefix}.paired.R2.fq.gz \\
			-s TMP/${prefix}.singleton.fq.gz \\
			-0 TMP/${prefix}.other.fq.gz \\
			TMP/jeter2.bam

	gunzip -c TMP/${prefix}.singleton.fq.gz | paste - - - - | wc -l 1>&2
	gunzip -c TMP/${prefix}.other.fq.gz | paste - - - - | wc -l 1>&2

	mv -v TMP/${prefix}.paired.R1.fq.gz ./
	mv -v TMP/${prefix}.paired.R2.fq.gz ./
	mv -v TMP/jeter.stats.txt ./${prefix}.stats.tsv
fi

if ${keep_bam}
then

	samtools view  \\
		--threads ${task.cpus} \\
		--reference "${fasta}" \\
		-O "CRAM,level=${level}" \\
		-o TMP/jeter.cram \\
		TMP/jeter.bam

	samtools index \\
		--threads ${task.cpus} \\
		TMP/jeter.cram

	mv -v TMP/jeter.cram "${prefix}.cram"
	mv -v TMP/jeter.cram.crai "${prefix}.cram.crai"
fi

cat << EOF > versions.yml
"${task.process}":
    samtools:\$(samtools  --version | head -n 1| cut -d ' ' -f2)
EOF
"""
}


process MAKE_SAMPLESHEET {
tag "${meta.id}"
input:  
        tuple val(meta),path(csv)
output: 
        tuple val(meta),path("*.csv"),emit:samplesheet
        path("versions.yml"),emit:versions
script: 
"""

echo '${meta.header}' > jeter.csv
sort -T . -t, -k1,1  '${csv}' >> jeter.csv


mv jeter.csv "samplesheet.${csv.name}"

touch versions.yml
"""
}
 
process MAKE_BOXPLOT {
tag "${meta.id}"
input:  
        tuple val(meta),path(f)
output: 
        tuple val(meta),path("*_mqc.yaml"),emit:yaml
        path("versions.yml"),emit:versions
script:
"""
cat << 'EOF' > jeter.yaml
id: "depthboxplox"
section_name: "Depth Before/After"
description: "Depth Before/After downsampling"
plot_type: "box"
pconfig:
  id: "depthboxplox"
  title: "Depth Before/After downsampling"
data:
EOF
cat "${f}" >> jeter.yaml

mv  jeter.yaml "${meta.id}_mqc.yaml"

touch versions.yml
"""
}
