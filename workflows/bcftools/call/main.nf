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
include { MULTIQC                     } from '../../../modules/multiqc'
include { BCFTOOLS_STATS              } from '../../../modules/bcftools/stats'
include { BCFTOOLS_CALL               } from '../../../modules/bcftools/call'
include { COMPILE_VERSIONS            } from '../../../modules/versions/main.nf'
include { runOnComplete               } from '../../../modules/utils/functions.nf'
include { makeKey                     } from '../../../modules/utils/functions.nf'
include { parseBoolean                } from '../../../modules/utils/functions.nf'
include { BEDTOOLS_MAKEWINDOWS        } from '../../../modules/bedtools/makewindows'
include { BED_CLUSTER                 } from '../../../modules/jvarkit/bedcluster'
include { PREPARE_ONE_REFERENCE       } from '../../../subworkflows/samtools/prepare.one.ref2'
include { PREPARE_USER_BED            } from '../../../subworkflows/bedtools/prepare.user.bed'
include { META_TO_BAMS                } from '../../../subworkflows/samtools/meta2bams2'
include { META_TO_PED                 } from '../../../subworkflows/pedigree/meta2ped'
include { isBlank                     } from '../../../modules/utils/functions'
include { READ_SAMPLESHEET            } from '../../../subworkflows/nf/read_samplesheet'
include { JVARKIT_BED_RENAME_CONTIGS  } from '../../../modules/jvarkit/bedrenamechr'
include { JVARKIT_VCF_SET_DICTIONARY as VCFSETDICT1} from '../../../modules/jvarkit/vcfsetdict'
include { BCFTOOLS_MERGE              } from '../../../modules/bcftools/merge3'
include { BCFTOOLS_CONCAT             } from '../../../modules/bcftools/concat3'






workflow {
	versions = channel.empty()
	multiqc = channel.empty()

	if(params.fasta==null) {
		exit(-1,"undefined --fasta");
		}
	if(params.samplesheet==null) {
		exit(-1,"undefined --samplesheet");
		}

	

	def metadata=[
		id: "bcftools"
		]


	PREPARE_ONE_REFERENCE(
		metadata.plus([
			with_scatter:true,
			with_bed:false,
			with_complement:false
			]),
		channel.fromPath(params.fasta)
			.map{f->[[id:f.baseName],f]}
		)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

	if(params.bed==null) {
			bed = PREPARE_ONE_REFERENCE.out.scatter_bed
			}
		else {
			PREPARE_USER_BED(
				metadata.plus(with_intersect:true) ,
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				PREPARE_ONE_REFERENCE.out.dict,
				PREPARE_ONE_REFERENCE.out.scatter_bed,
				channel.of([[id:"capture"],file(params.bed)])
				)
			versions = versions.mix(PREPARE_USER_BED.out.versions)
			multiqc = multiqc.mix(PREPARE_USER_BED.out.multiqc)
			bed = PREPARE_USER_BED.out.bed.toSortedlist().map{a->a[0]}
			}
		
	BEDTOOLS_MAKEWINDOWS(bed)
	versions =versions.mix(BEDTOOLS_MAKEWINDOWS.out.versions)
	bed_ch = BEDTOOLS_MAKEWINDOWS.out.bed
	
	BED_CLUSTER(
		PREPARE_ONE_REFERENCE.out.dict,
		bed_ch
		)
	versions =versions.mix(BED_CLUSTER.out.versions)
	bed_ch = BED_CLUSTER.out.bed
		.flatMap{_meta,f->f}
		.map{f->[[id:"${f.toRealPath().toString().md5()}"],f]}

	

/*

  bed = BED_CLUSTER.out.bed.flatMap{
		def L=[];
		for(f in it[1]) {
			L.add([[id:f.name],f]);
			}
		return L;
		}*/


	def _gtf  =    [ metadata, file(params.gtf) ]
	def _pedigree = [ metadata, []]

	
	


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
			.map{meta,bam,bai,_fasta,_fai,_dict->[[id:"${meta.fasta_id}.${meta.batch_id?:meta.id}",fasta_id:meta.fasta_id],bam,bai]}
			.groupTuple()
			.map{meta,bams,bais->[meta,bams.plus(bais)]}
			.map{meta,array->[meta,array.sort()]}
			.map{meta,array->[meta.plus(id:makeKey(array)),array]}
		
		fastas1 = META_TO_BAMS.out.bams
			.map{meta,_bam,_bai,fasta,fai,dict->[[id:meta.fasta_id,fasta_id:meta.fasta_id],fasta,fai,dict]}
			.combine(PREPARE_ONE_REFERENCE.out.dict)
			.map{meta,fasta,fai,dict1,meta2,_dict2->[meta2.plus(meta),fasta,fai,dict1]}//add ucsc name
			.unique()

		

		dispatch_ch = fastas1.combine(bed_ch)
			.multiMap{meta,_fasta,_fai,dict,meta2,bed_f->
				dict: [meta,dict]
				bed: [meta2.plus(fasta_id:meta.fasta_id),bed_f]
				}

		JVARKIT_BED_RENAME_CONTIGS(
			dispatch_ch.dict,
			dispatch_ch.bed
			)
		versions = versions.mix(JVARKIT_BED_RENAME_CONTIGS.out.versions)
		

		dispatch_ch = bams_ch.combine(fastas1)
			.filter{meta1,_bam_bai,meta2,_fasta,_fai,_dict->meta1.fasta_id == meta2.fasta_id}
			.combine(JVARKIT_BED_RENAME_CONTIGS.out.bed)
			.filter{meta1,_bam_bai,meta2,_fasta,_fai,_dict,meta3,_bed_f->meta1.fasta_id == meta2.fasta_id && meta1.fasta_id == meta3.fasta_id}
			.multiMap{meta1,bam_bai,meta2,fasta,fai,_dict,meta3,bed_f->
				fasta: [meta2,fasta]
				fai: [meta2,fai]
				bam_bed: [meta1.plus(bed_id:meta3.id),bam_bai,bed_f]
			}

		BCFTOOLS_CALL(
			dispatch_ch.fasta,
			dispatch_ch.fai,
			[[id:"noped"],[]],
			[[id:"npploidy"],[]],
			dispatch_ch.bam_bed
			)
		versions = versions.mix(BCFTOOLS_CALL.out.versions)

		VCFSETDICT1(
			PREPARE_ONE_REFERENCE.out.dict,
			BCFTOOLS_CALL.out.vcf.map{meta,vcf,tbi,_bed->[meta,vcf,tbi]}
			)
		versions = versions.mix(VCFSETDICT1.out.versions)


		BCFTOOLS_MERGE(
			VCFSETDICT1.out.vcf
				.map{meta,vcf,tbi->[[id:meta.bed_id],[vcf,tbi]]}
				.groupTuple()
				.map{meta,array->[meta, array.flatten().sort()]}
			)
		versions = versions.mix(BCFTOOLS_MERGE.out.versions)

		BCFTOOLS_CONCAT(
			BCFTOOLS_MERGE.out.vcf
				.flatMap{_meta,vcf,tbi->[vcf,tbi]}
				.collect()
				.map{array->[[id:metadata.id],array.sort()]}
			)
		versions = versions.mix(BCFTOOLS_CONCAT.out.versions)


	
	if(parseBoolean(params.with_stats)) {
		BCFTOOLS_STATS(
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			[[id:"nobed"],[]],
			[[id:"nogtf"],[]],
			[[id:"no_samples"],[]],
			BCFTOOLS_CONCAT.out.vcf.map{meta,vcf,tbi->[meta,[vcf,tbi]]}
			)
		versions = versions.mix(BCFTOOLS_STATS.out.versions)
		multiqc = multiqc.mix(BCFTOOLS_STATS.out.stats)
		}
	
	if(parseBoolean(params.with_multiqc)) {
		COMPILE_VERSIONS(versions.collect())
		multiqc = multiqc.mix(COMPILE_VERSIONS.out.multiqc.map{f->[[id:"versions"],f]})

		
		MULTIQC(
			[[id:"no_mqc_config"],[]],
			multiqc.map{_meta,f->f}.collect().map{array->[[id:metadata.id],array.sort()]}
			)
		}

	runOnComplete(workflow)
	}




