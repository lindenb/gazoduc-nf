
/*

THIS FILE WAS GENERATED DO NOT EDIT !!!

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



include { runOnComplete;dumpParams                 } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { makeKey                                  } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref2'
include { ENCODE_BLACKLIST                         } from '../../modules/encode/blacklist' 
include { BEDTOOLS_SUBTRACT                        } from '../../modules/bedtools/subtract' 
include { BEDTOOLS_INTERSECT                       } from '../../modules/bedtools/intersect' 
include { BED_CLUSTER                              } from '../../modules/jvarkit/bedcluster'
include { HAPLOTYPECALLER_MAKE as HAPLOTYPECALLER  } from '../../subworkflows/gatk/haplotypecaller.make'
include { BEDTOOLS_MAKEWINDOWS                     } from '../../modules/bedtools/makewindows'
include { JVARKIT_VCFFILTERJDK                     } from '../../modules/jvarkit/vcffilterjdk'
include { BCFTOOLS_NORM                            } from '../../modules/bcftools/norm'
include { BCFTOOLS_INDEX                           } from '../../modules/bcftools/index'
include { MERGE_VCFS                               } from '../../modules/gatk/mergevcfs'
include { META_TO_BAMS                             } from '../../subworkflows/samtools/meta2bams2'
include { READ_SAMPLESHEET                         } from '../../subworkflows/nf/read_samplesheet'
include { GATK_GENOTYPE_VCF_RECURSIVE              } from '../../modules/gatk/genotypevcf.recursive'
include { JVARKIT_VCFGNOMAD                        } from '../../modules/jvarkit/vcfgnomad'
include { SPLIT_N_VARIANTS                         } from '../../modules/jvarkit/splitnvariants'

workflow {
  versions = channel.empty()
  multiqc = channel.empty()


	def metadata = [id:"ultrares"]
	versions = channel.empty()
	multiqc  = channel.empty()


	if(params.fasta==null) {
			exit(-1,"undefined --fasta");
			}
	
    if(params.jvarkit_filter==null) {
			exit(-1,"undefined --jvarkit_filter");
			}
	 if(params.samplesheet==null) {
			exit(-1,"undefined --samplesheet");
			}
  
  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
	PREPARE_ONE_REFERENCE(
			metadata.plus([
				with_bed:false,
				with_scatter:true,
				with_complement:true
			]),
			channel.of(params.fasta)
				.map{f->file(f,checkIfExists:true)}
				.map{f->[[id:f.baseName],f]}
			)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)



  /***************************************************
   *
   *  READ BAM SAMPLESSHEET
   *
   */
	READ_SAMPLESHEET(
        [arg_name:"samplesheet"],
        params.samplesheet
        )
	versions = versions.mix(READ_SAMPLESHEET.out.versions)


	META_TO_BAMS(
		metadata,
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		READ_SAMPLESHEET.out.samplesheet
		)
	versions = versions.mix(META_TO_BAMS.out.versions)

	all_references= META_TO_BAMS.out.bams
		.map{_meta,_bam,_bai,fasta,fai,dict->[fasta,fai,dict]}
		.unique()
		.map{fasta,fai,dict->[fasta.name,[fasta,fai,dict]]}
		.groupTuple()
		.flatMap{_meta,array->array}
		.collect()
		.map{array->[[id:"all_references"],array.sort()]}


	
	if(params.vcf==null) {
	

		/***************************************************
		*
		*  MAKE BED
		*
		*/
		if(params.bed==null) {
			bed_ch = PREPARE_ONE_REFERENCE.out.scatter_bed
			}
		else
			{
			BEDTOOLS_INTERSECT(
				PREPARE_ONE_REFERENCE.out.fai,
				channel.of(params.bed)
					.map{bed->file(bed)}
					.map{bed->[[id:bed.baseName],bed]}
					.combine(PREPARE_ONE_REFERENCE.out.scatter_bed)
					.map{meta1,bed1,_meta2,bed2->[meta1,bed1,bed2]}
				)
			versions = versions.mix(BEDTOOLS_INTERSECT.out.versions)
			bed_ch = BEDTOOLS_INTERSECT.out.bed
			}

		
		/***************************************************
		*
		* Download encode black list
		*
		*/
		ENCODE_BLACKLIST(PREPARE_ONE_REFERENCE.out.dict)
		versions = versions.mix(ENCODE_BLACKLIST.out.versions)
		BEDTOOLS_SUBTRACT(bed_ch.combine(ENCODE_BLACKLIST.out.bed).map{meta1,bed1,_meta2,bed2->[meta1,bed1,bed2]})
		versions = versions.mix(BEDTOOLS_SUBTRACT.out.versions)
		bed_ch = BEDTOOLS_SUBTRACT.out.bed

		BEDTOOLS_MAKEWINDOWS( bed_ch )
		versions = versions.mix(BEDTOOLS_MAKEWINDOWS.out.versions)


		/* if it's an exome , group the small genome together in BED */
		BED_CLUSTER(
			PREPARE_ONE_REFERENCE.out.dict,
			BEDTOOLS_MAKEWINDOWS.out.bed
			)
		versions = versions.mix(BED_CLUSTER.out.versions)
		bed_ch = BED_CLUSTER.out.bed
			.map{_meta,bed->bed}
			.map{fit->(fit instanceof List)?fit:[fit]}
			.flatMap()
			.map{bed->[[id:bed.baseName],bed]}
		
		/***************************************************
		*
		* Run Hapcaller on CASES
		*
		*/
	HAPLOTYPECALLER(
		metadata.plus(
			gvcf_merge_method : "combinegvcfs",
			with_split_bed: false,
			batch_size : 10,
			with_concat: false
			),
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		all_references ,
		[[id:"nodbsnp"],[],[]],
		[[id:"noped"],[]],
		bed_ch,
		META_TO_BAMS.out.bams
			.filter{meta,_bam,_bai,_fasta,_fai,_dict->meta.status=="case"}
			.map{meta,bam,bai,_fasta,_fai,_dict->[meta,bam,bai]}
		)
	versions = versions.mix(HAPLOTYPECALLER.out.versions)
	multiqc = multiqc.mix(HAPLOTYPECALLER.out.multiqc)
	vcf_ch = 	HAPLOTYPECALLER.out.vcf_bed_ch.map{meta,vcf,tbi,_bed->[meta,vcf,tbi]}
	}
else
	{
	vcf_ch = channel.of([[id:"user_vcf"],file("${params.vcf}",checkIfExists:true),file(params.vcf+".tbi",checkIfExists:true)])
	}
  
  vcf_ch = vcf_ch.map{meta,vcf,_tbi->[meta,vcf]}
 
	/**
	 *
	 * NORM
	 *
	 */
	if(parseBoolean(params.with_norm)) { 
		BCFTOOLS_NORM(
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			vcf_ch
			)
		versions = versions.mix(BCFTOOLS_NORM.out.versions)
		vcf_ch = BCFTOOLS_NORM.out.vcf
		}

   jvarkit_filter = [[id:"jvarkit_filter"],file(params.jvarkit_filter)]
	JVARKIT_VCFFILTERJDK(
		jvarkit_filter,
		[[id:"no_ped"],[]],
		vcf_ch
		)
	versions = versions.mix(JVARKIT_VCFFILTERJDK.out.versions)
	vcf_ch = JVARKIT_VCFFILTERJDK.out.vcf

	/**
	 *
	 * GNOMAD
	 *
	 */
	if(parseBoolean(params.with_gnomad) && !isBlank(params.gnomad)) {
		gnomad_ch = [
			[id:"gnomad"],
			file("${params.gnomad}",checkIfExists:true),
			file("${params.gnomad}.tbi",checkIfExists:true)
			]

		JVARKIT_VCFGNOMAD(
			gnomad_ch,
			vcf_ch
			)
		versions = versions.mix(JVARKIT_VCFGNOMAD.out.versions)
		vcf_ch = JVARKIT_VCFGNOMAD.out.vcf
		}



    BCFTOOLS_INDEX(vcf_ch)
    versions = versions.mix(BCFTOOLS_INDEX.out.versions)
	vcf_ch = BCFTOOLS_INDEX.out.vcf

	if((params.split_n_variants as int)>0) {
		SPLIT_N_VARIANTS(
			[[id:"nobed"],[]],
			vcf_ch
			)
		versions = versions.mix(SPLIT_N_VARIANTS.out.versions)

		vcf_ch = SPLIT_N_VARIANTS.out.vcf.flatMap{_meta,vcf->vcf}.map{vcf->["${vcf.toRealPath()}.tbi",vcf]}
				.join(SPLIT_N_VARIANTS.out.tbi.flatMap{_meta,tbi->tbi}.map{tbi->["${tbi.toRealPath()}",tbi]})
				.map{path,vcf,tbi->[[id:makeKey("${path}")],vcf,tbi]}
		}



	controls_files = META_TO_BAMS.out.bams
		.filter{meta,_bam,_bai,_fa,_fai,_dict->meta.status!="case"}
		.map{_meta,bam,bai,_fa,_fai,_dict->[bam,bai]}
		.flatMap()
		.map{f->"${f.toRealPath()}"}
        	.collectFile(name: 'all_controls.list', newLine: true, sort:true)
	        .map{f->[[id:"controls"],f]}
		.toSortedList()
		.map{a->a[0]}

	GATK_GENOTYPE_VCF_RECURSIVE(
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		all_references,
		jvarkit_filter,
		vcf_ch,
		controls_files
		)
	versions = versions.mix(GATK_GENOTYPE_VCF_RECURSIVE.out.versions)

  MERGE_VCFS(
	GATK_GENOTYPE_VCF_RECURSIVE.out.vcf.map{_meta,vcf,tbi->[vcf,tbi]}
		.flatMap()
		.collect()
		.map{files->[metadata,files.sort()]}
  	)
  versions = versions.mix(MERGE_VCFS.out.versions)

	
  runOnComplete(workflow);

}
