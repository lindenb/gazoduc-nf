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
include { validateParameters                       } from 'plugin/nf-schema'
include { paramsHelp                               } from 'plugin/nf-schema'
include { paramsSummaryLog                         } from 'plugin/nf-schema'
include { samplesheetToList                        } from 'plugin/nf-schema'
include { BCFTOOLS_MERGE as  BCFTOOLS_MERGE1       } from '../../modules/bcftools/merge3'
include { BCFTOOLS_MERGE as  BCFTOOLS_MERGE2       } from '../../modules/bcftools/merge3'
include { BCFTOOLS_GENOTYPE                        } from '../../modules/bcftools/genotype'
include { META_TO_BAMS                             } from '../../subworkflows/samtools/meta2bams2'
include { READ_SAMPLESHEET                         } from '../../subworkflows/nf/read_samplesheet'
include { GATK_GENOTYPE_VCF                        } from '../../modules/gatk/genotypevcf'
include { makeKey                                  } from '../../modules/utils/functions.nf'
include { SPLIT_N_VARIANTS                         } from '../../modules/jvarkit/splitnvariants'
include { flatMapByIndex                           } from '../../modules/utils/functions.nf'
include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref'
include { MULTIQC                                  } from '../../modules/multiqc'
include { COMPILE_VERSIONS                         } from '../../modules/versions'
include { VCF_INPUT                                } from '../../subworkflows/nf/vcf_input'
include { JVARKIT_VCF_SET_DICTIONARY as VCFSETDICT1} from '../../modules/jvarkit/vcfsetdict'
include { JVARKIT_VCF_SET_DICTIONARY as VCFSETDICT2} from '../../modules/jvarkit/vcfsetdict'
include { DOWNLOAD_GNOMAD_SV                       } from '../../modules/gnomad_sv/download.vcf'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW1          } from '../../modules/bcftools/view'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX1        } from '../../modules/bcftools/index'
include { GRAPHTYPER_GENOTYPE_SV                   } from '../../modules/graphtyper/genotype_sv'
include { VCF_TO_CONTIGS                           } from '../../subworkflows/bcftools/vcf2contigs'
include { BCFTOOLS_CONCAT as BCFTOOLS_CONCAT1      } from '../../modules/bcftools/concat3'
include { JVARKIT_VCFSTATS                         } from '../../modules/jvarkit/vcfstats'
include { META_TO_PED                              } from '../../subworkflows/pedigree/meta2ped'


workflow {
		versions =Channel.empty()
		multiqc = Channel.empty()

		if(!workflow.stubRun) {
			validateParameters()
			}

		if( params.help ) {
			log.info(paramsHelp())
			exit 0
			} 
		else {
			// Print summary of supplied parameters
			log.info paramsSummaryLog(workflow)
			}

		if(params.fasta==null) {
			log.error("undefined --fasta")
			exit -1
			}
		//def main_fasta_id = file(params.fasta).toRealPath().toString().md5()

		if(params.samplesheet==null) {
			log.error("undefined --samplesheet")
			exit -1
			}


		def metadata = [id:"sv.genotyping"]

		PREPARE_ONE_REFERENCE(
			metadata.plus(skip_scatter:true),
			Channel.fromPath(params.fasta).map{[[id:it.baseName],it]}
			)
		versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

    	/* Read samplesheet */
		READ_SAMPLESHEET(
			metadata.plus([arg_name:"samplesheet"]),
			params.samplesheet
			)
		versions = versions.mix(READ_SAMPLESHEET.out.versions)

 		


        DOWNLOAD_GNOMAD_SV( PREPARE_ONE_REFERENCE.out.dict )
        versions = versions.mix(DOWNLOAD_GNOMAD_SV.out.versions)

		VCF_TO_CONTIGS(metadata, DOWNLOAD_GNOMAD_SV.out.vcf)
		versions = versions.mix(VCF_TO_CONTIGS.out.versions)

        BCFTOOLS_VIEW1(
            [[id:"nobed"],[]],
            [[id:"nosamples"],[]],
            VCF_TO_CONTIGS.out.vcf.map{meta,vcf,tbi->[meta.plus(id:"${vcf.baseName}.${meta.contig}"),vcf,tbi]}
            )
        versions = versions.mix(BCFTOOLS_VIEW1.out.versions)

        BCFTOOLS_INDEX1(BCFTOOLS_VIEW1.out.vcf)
        versions = versions.mix(BCFTOOLS_INDEX1.out.versions)


		/** extract BAM/bai/fasta/fai/dict from samplesheet */
		META_TO_BAMS(
			metadata,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			READ_SAMPLESHEET.out.samplesheet
			)
        
		versions = versions.mix(META_TO_BAMS.out.versions)
        
		/***************************************************
        *
        *  MAKE PEDIGREE
        *
        */
        META_TO_PED(
			metadata,
			Channel.empty(),
			META_TO_BAMS.out.bams.map{meta,_bam,_bai,_fasta,_fai,_dict->meta}
			)
        versions = versions.mix(META_TO_PED.out.versions)


        //add fasta-id
		bams = META_TO_BAMS.out.bams.map{meta,bam,bai,fasta,fai,dict->[
			meta.plus([fasta_id:fasta.toRealPath().toString().md5()]),
			bam,
			bai,
			fasta,
			fai,
			dict
			]}

        
        all_references = bams.map{meta,_bam,_bai,fasta,fai,dict->[
				[id:meta.fasta_id,fasta_id: meta.fasta_id],
				fasta,
				fai,
				dict
				]}
			.groupTuple()
			.map{meta,fastas,fais,dicts->[meta,fastas.sort()[0],fais.sort()[0],dicts.sort()[0]]}
		
		all_references.count().map{c->"number of references: ${c}"}.view()



		/** convert VCF input for each type of reference */
		dispatch_ch = BCFTOOLS_INDEX1.out.vcf.combine(all_references)
			.multiMap{meta1,vcf,tbi,meta2,fasta,fai,dict->
				dict: [meta2, dict]
				vcf: [meta1.plus(fasta_id:meta2.fasta_id),vcf,tbi]
				}
		
		VCFSETDICT1(
			dispatch_ch.dict,
			dispatch_ch.vcf
			)
		versions = versions.mix(VCFSETDICT1.out.versions)

        dispatch_ch = VCFSETDICT1.out.vcf
            .combine(bams)
            .filter{meta1,_vcf,_tbi,meta2,_bam,_bai,_fasta,_fai,_dict->meta1.fasta_id==meta2.fasta_id}
            .multiMap{meta1,vcf,tbi,meta2,bam,bai,fasta,fai,dict->
				fasta: [meta2,fasta]
                fai: [meta2,fai]
                dict: [meta2,dict]
                vcf: [meta1.plus(id:"${meta1.id}.${meta2.id}"),vcf,tbi]
                bam: [meta2,[bam,bai]]
		}
        GRAPHTYPER_GENOTYPE_SV(
            dispatch_ch.fasta,
            dispatch_ch.fai,
            dispatch_ch.dict,
            dispatch_ch.bam,
            dispatch_ch.vcf
            )
        versions = versions.mix(GRAPHTYPER_GENOTYPE_SV.out.versions)
		
		
		BCFTOOLS_MERGE1(GRAPHTYPER_GENOTYPE_SV.out.vcf
			.map{meta,vcf,tbi->[[id:"${meta.fasta_id}.${meta.contig}",contig:meta.contig,fasta_id:meta.fasta_id],vcf,tbi]}
			.flatMap{meta,vcf,tbi->[[meta,vcf],[meta,tbi]]}
			.groupTuple()
			.map{meta,files->[meta,files.sort()]}
			)
		versions = versions.mix(BCFTOOLS_MERGE1.out.versions)

		BCFTOOLS_CONCAT1(BCFTOOLS_MERGE1.out.vcf
			.map{meta,vcf,tbi->[[id:meta.fasta_id],vcf,tbi]}
			.flatMap{meta,vcf,tbi->[[meta,vcf],[meta,tbi]]}
			.groupTuple()
			.map{meta,files->[meta,files.sort()]}
			)
		versions = versions.mix(BCFTOOLS_CONCAT1.out.versions)

		VCFSETDICT2(
			PREPARE_ONE_REFERENCE.out.dict,
			BCFTOOLS_CONCAT1.out.vcf
			)
		versions = versions.mix(VCFSETDICT2.out.versions)


		BCFTOOLS_MERGE2(
			VCFSETDICT2.out.vcf
				.flatMap{_meta,vcf,tbi->[vcf,tbi]}
				.collect()
				.map{files->[metadata,files.sort()]}
			)
		versions = versions.mix(BCFTOOLS_MERGE2.out.versions)


		JVARKIT_VCFSTATS(
			META_TO_PED.out.sample2status,
			BCFTOOLS_MERGE2.out.vcf
			)
		versions = versions.mix(JVARKIT_VCFSTATS.out.versions)
		/**
         * At the end, make QC, make versions, zip results
         */
        COMPILE_VERSIONS(versions.collect().map{it.sort()})

        MULTIQC(
                [[id:"noconfig"],[]],
                multiqc.map{meta,f->f}
					.mix(COMPILE_VERSIONS.out.multiqc)
					.collect()
					.map{files->[[id:"sv_genotyping"],files.sort()]}
                )
        }
runOnComplete(workflow)
