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

include { validateParameters                       } from 'plugin/nf-schema'
include { paramsHelp                               } from 'plugin/nf-schema'
include { paramsSummaryLog                         } from 'plugin/nf-schema'
include { samplesheetToList                        } from 'plugin/nf-schema'
include { BCFTOOLS_CONCAT                          } from '../../../modules/bcftools/concat3'
include {runOnComplete                             } from '../../../modules/utils/functions.nf'
include {makeKey                                   } from '../../../modules/utils/functions.nf'
include { isBlank                                  } from '../../../modules/utils/functions.nf'
include { flatMapByIndex                           } from '../../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                    } from '../../../subworkflows/samtools/prepare.one.ref'
include { VCF_INPUT                                } from '../../../subworkflows/nf/vcf_input'
include { VCF_TO_CONTIGS                           } from '../../../subworkflows/bcftools/vcf2contigs'
include { SPLIT_N_VARIANTS                         } from '../../../modules/jvarkit/splitnvariants'
include { SNPEFF_DOWNLOAD                          } from '../../../modules/snpeff/download'
include { SNPEFF_APPLY                             } from '../../../modules/snpeff/apply'
include { JVARKIT_VCF_FLATTEN                      } from '../../../modules/jvarkit/vcfflatten'
include { JVARKIT_VCFGNOMAD                        } from '../../../modules/jvarkit/vcfgnomad'
include { JVARKIT_VCFSTATS                         } from '../../../modules/jvarkit/vcfstats'
include { VCF_BIOALCIDAEJDK                        } from '../../../modules/jvarkit/vcf.bioalcidaejdk'
include { JVARKIT_VCF_TO_TABLE as VCF_TO_TABLE_TXT } from '../../../modules/jvarkit/vcf2table'
include { JVARKIT_VCF_TO_TABLE as VCF_TO_TABLE_HTML} from '../../../modules/jvarkit/vcf2table'
include { JVARKIT_VCF_TO_XLS                       } from '../../../modules/jvarkit/vcf2xls'
include { GROUP_BY_GENE                            } from '../../../modules/jvarkit/groupbygene'
include { FUNCTIONAL_ANNOT_SNV                     } from '../../../subworkflows/annotsnv/functional'
include { BCFTOOLS_INDEX                           } from '../../../modules/bcftools/index'
include { BCFTOOLS_COUNT                           } from '../../../modules/bcftools/count'
include { BCFTOOLS_CONTRAST as CONTRAST1           } from '../../../modules/bcftools/contrast'
include { BCFTOOLS_CONTRAST as CONTRAST2           } from '../../../modules/bcftools/contrast'
include { ALPHAMISSENSE_DOWNLOAD                   } from '../../../modules/alphamissense/download'
include { ALPHAMISSENSE_ANNOTATE                   } from '../../../modules/alphamissense/annotate'
include { CADD_APPLY                               } from '../../../modules/cadd/apply'
include { COMPILE_VERSIONS                         } from '../../../modules/versions/main.nf'
include { CLINVAR_DOWNLOAD                         } from '../../../modules/clinvar/download'
include { CLINVAR_ANNOTATE                         } from '../../../modules/clinvar/annotate'
include { SIMPLE_VEP                               } from '../../../modules/vep/simple'
include { MULTIQC                                  } from '../../../modules/multiqc'
include { JVARKIT_VCF_BIGWIG                       } from '../../../modules/jvarkit/vcfbigwig'
workflow  {
		versions = Channel.empty()
		multiqc = Channel.empty()
		def metadata = [id:"annot"]

		PREPARE_ONE_REFERENCE(
			metadata.plus(skip_scatter:true),
			Channel.fromPath(params.fasta).map{[[id:it.baseName],it]}
			)
		versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)
		
		VCF_INPUT(metadata.plus([
				path: params.vcf,
				arg_name: "vcf",
				require_index : true,
				required: true,
				unique : false
				]))
		versions = versions.mix(VCF_INPUT.out.versions)

		VCF_TO_CONTIGS( metadata,VCF_INPUT.out.vcf )
		versions = versions.mix(VCF_TO_CONTIGS.out.versions)

		SPLIT_N_VARIANTS(
			[[id:"bed"],(params.bed?file(params.bed):([]))],
			VCF_TO_CONTIGS.out.vcf
			)
		versions = versions.mix(SPLIT_N_VARIANTS.out.versions)
		vcf = SPLIT_N_VARIANTS.out.vcf.flatMap{flatMapByIndex(it,1)}.map{_meta,vcf->[[id:makeKey(vcf)],vcf]}


		FUNCTIONAL_ANNOT_SNV(
			metadata.plus(
				with_vep: (params.vep_directory!=null && parseBoolean(params.with_vep)),
				with_snpeff : (params.snpeff_database_directory!=null && parseBoolean(params.with_snpeff)),
				with_bcftools_csq : (params.gff3!=null && parseBoolean(params.with_bcftools_csq)),
				with_filterso : !isBlank(params.soacn)
				),
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			[[id:"vepdir"],(params.vep_directory==null?([]):file( params.vep_directory))],
			Channel.of([[id:"snpeff"],(params.snpeff_database_directory==null?([]):file(params.snpeff_database_directory))]),
			[[id:"gff3"],(params.gff3!=null?file(params.gff3):([])), (params.gff3!=null?file(params.gff3+".tbi"):([])) ],
			vcf
			)
		vcf = FUNCTIONAL_ANNOT_SNV.out.vcf
		versions = versions.mix(FUNCTIONAL_ANNOT_SNV.out.versions)
		multiqc = multiqc.mix(FUNCTIONAL_ANNOT_SNV.out.multiqc)

		if(!isBlank(params.gnomad) && parseBoolean(params.with_gnomad)) {
			JVARKIT_VCFGNOMAD(
				[[id:"gnomad"],file(params.gnomad),file(params.gnomad+".tbi")],
				vcf
				)
			versions = versions.mix(JVARKIT_VCFGNOMAD.out.versions)
			vcf = JVARKIT_VCFGNOMAD.out.vcf
			}
		
		/**
		 * Apply BCFTOOLS contrast
		 */
		if(params.cases!=null && params.controls!=null) {
			CONTRAST1(
				[[id:"cases"],file(params.cases)],
				[[id:"controls"],file(params.controls)],
				vcf
				)
			versions = versions.mix(CONTRAST1.out.versions)
			vcf = CONTRAST1.out.vcf
			}

		/**
		 * Add CADD annotation
		 */
		if(params.cadd!=null && parseBoolean(params.with_cadd)) {
			cadd = [[id:"cadd"],file("${params.cadd}"),file("${params.cadd}.tbi")]
			CADD_APPLY(
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				PREPARE_ONE_REFERENCE.out.dict,
				cadd,
				vcf
				)
			versions = versions.mix(CADD_APPLY.out.versions)
			vcf = CADD_APPLY.out.vcf
			}
		/**
		 * PHYLOP
		 */
		if(params.local_phyloPBigWig!=null && parseBoolean(params.with_phyloPBigWig)) {
			phylop = [[id:"phylop"],file("${params.local_phyloPBigWig}")]
			JVARKIT_VCF_BIGWIG(
				phylop,
				vcf
				)
			versions = versions.mix(JVARKIT_VCF_BIGWIG.out.versions)
			vcf = JVARKIT_VCF_BIGWIG.out.vcf
			}

		/**
		 * Index VCF
		 */
		BCFTOOLS_INDEX(vcf)
		versions = versions.mix(BCFTOOLS_INDEX.out.versions)
		vcf = BCFTOOLS_INDEX.out.vcf

		/**
		 * Add ALPHAMISSENSE
		 */
		if(parseBoolean(params.with_alphamissense)) {
			ALPHAMISSENSE_DOWNLOAD(PREPARE_ONE_REFERENCE.out.dict)
			versions = versions.mix(ALPHAMISSENSE_DOWNLOAD.out.versions)
			
			ALPHAMISSENSE_ANNOTATE(
				ALPHAMISSENSE_DOWNLOAD.out.output,
				vcf
				)
			versions = versions.mix(ALPHAMISSENSE_ANNOTATE.out.versions)
			vcf = ALPHAMISSENSE_ANNOTATE.out.vcf
			}

		 /**
		  *
		  * CLINVAR
		  *
		  */
		if(parseBoolean(params.with_clinvar)) {
			CLINVAR_DOWNLOAD(
				PREPARE_ONE_REFERENCE.out.dict,
				)
			versions = versions.mix(CLINVAR_DOWNLOAD.out.versions)

			CLINVAR_ANNOTATE(
				CLINVAR_DOWNLOAD.out.vcf,
				vcf
				)
			versions = versions.mix(CLINVAR_ANNOTATE.out.versions)
			vcf = CLINVAR_ANNOTATE.out.vcf
			}

		/**
		 * Concat all VCF chunks
		 */
		BCFTOOLS_CONCAT(
			vcf.map{_meta,vcffile,tbi->[vcffile,tbi]}
				.flatMap()
				.collect()
				.map{files->[metadata,files.sort()]}
			)
		versions = versions.mix(BCFTOOLS_CONCAT.out.versions)


		if(params.cases!=null && params.controls!=null) {
			JVARKIT_VCF_FLATTEN(BCFTOOLS_CONCAT.out.vcf.map{m,f,t->[m,f]})
			versions = versions.mix(JVARKIT_VCF_FLATTEN.out.versions)
			
			CONTRAST2(
				[[id:"cases"],file(params.cases)],
				[[id:"controls"],file(params.controls)],
				JVARKIT_VCF_FLATTEN.out.vcf
				)
			versions = versions.mix(CONTRAST2.out.versions)
			}

		BCFTOOLS_COUNT(BCFTOOLS_CONCAT.out.vcf.map{meta,vcf,_tbi->[meta,vcf]})
		versions = versions.mix(BCFTOOLS_COUNT.out.versions)

		vcf_for_summary = BCFTOOLS_CONCAT.out.vcf
			.join(BCFTOOLS_COUNT.out.count)
			.map{meta,vcf,tbi,num->[meta.plus(count:(num as int)),vcf]}
			.filter{meta,_vcf->((params.max_variants_for_summary as int) < 0 || meta.count <= (params.max_variants_for_summary as int) && meta.count>0)}

		VCF_TO_TABLE_TXT(
			[[id:"noped"],[]],
			vcf_for_summary
			)
		versions = versions.mix(VCF_TO_TABLE_TXT.out.versions)

		VCF_TO_TABLE_HTML(
			[[id:"noped"],[]],
			vcf_for_summary
			)
		versions = versions.mix(VCF_TO_TABLE_HTML.out.versions)

		VCF_BIOALCIDAEJDK(
			[[id:"script"],file("${moduleDir}/display.jjs1.code")],
			[[id:"noped"],[]],
			vcf_for_summary
			)
		versions = versions.mix(VCF_BIOALCIDAEJDK.out.versions)

		JVARKIT_VCF_TO_XLS( vcf_for_summary )
		versions = versions.mix(JVARKIT_VCF_TO_XLS.out.versions)


		GROUP_BY_GENE(
			[[id:"cases"],(params.cases!=null?file(params.cases):([]))],
			[[id:"controls"],(params.controls!=null?file(params.controls):([]))],
			BCFTOOLS_CONCAT.out.vcf.map{m,f,t->[m,f]}
			)
		versions = versions.mix(GROUP_BY_GENE.out.versions)

		JVARKIT_VCFSTATS(
			[[id:"sample2pop"],[]],
			BCFTOOLS_CONCAT.out.vcf
			)
		versions = versions.mix(JVARKIT_VCFSTATS.out.versions)
		multiqc = multiqc.mix(JVARKIT_VCFSTATS.out.json.flatMap{flatMapByIndex(it,1)})

		COMPILE_VERSIONS(versions.collect())
		
		MULTIQC(
			[[id:"noconfig"],[]] ,
			multiqc
				.map{meta,f->f}
				.mix(COMPILE_VERSIONS.out.multiqc)
				.collect()
				.map{files->[metadata,files.sort()]}
			)

	}



