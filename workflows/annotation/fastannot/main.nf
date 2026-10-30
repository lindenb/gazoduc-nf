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
include { PREPARE_ONE_REFERENCE                    } from '../../../subworkflows/samtools/prepare.one.ref2'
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
include { CADD_APPLY                               } from '../../../modules/cadd/apply'
include { COMPILE_VERSIONS                         } from '../../../modules/versions/main.nf'
include { CLINVAR_DOWNLOAD                         } from '../../../modules/clinvar/download'
include { CLINVAR_ANNOTATE                         } from '../../../modules/clinvar/annotate'
include { SIMPLE_VEP                               } from '../../../modules/vep/simple'
include { MULTIQC                                  } from '../../../modules/multiqc'
include { JVARKIT_VCF_BIGWIG                       } from '../../../modules/jvarkit/vcfbigwig'
include { BCFTOOLS_ANNOTATE_TABIX as AM_ANNOT      } from '../../../modules/bcftools/annotate.tabix'
include { ECHO as ECHO_AM_COLUMNS                  } from '../../../modules/utils/echo'
include { ECHO as ECHO_AM_HEADERS                  } from '../../../modules/utils/echo'
include { BED_TO_HILBERT                           } from '../../../modules/jvarkit/bed2hilbert'
include { BCFTOOLS_ANNOTATE_TABIX as PAI_ANNOT     } from '../../../modules/bcftools/annotate.tabix'
include { BCFTOOLS_ANNOTATE_TABIX as ENSREG_ANNOT  } from '../../../modules/bcftools/annotate.tabix'
include { BCFTOOLS_ANNOTATE_TABIX as DOSAGE_ANNOT_HI} from '../../../modules/bcftools/annotate.tabix'
include { BCFTOOLS_ANNOTATE_TABIX as DOSAGE_ANNOT_TI} from '../../../modules/bcftools/annotate.tabix'
include { BCFTOOLS_ANNOTATE_TABIX as REVEL_ANNOT   } from '../../../modules/bcftools/annotate.tabix'
include { BCFTOOLS_ANNOTATE_TABIX as HMC_ANNOT     } from '../../../modules/bcftools/annotate.tabix'
include { BCFTOOLS_ANNOTATE_TABIX as LCR_ANNOT     } from '../../../modules/bcftools/annotate.tabix'
include { ECHO as ECHO_PAI_COLUMNS                 } from '../../../modules/utils/echo'
include { ECHO as ECHO_PAI_HEADERS                 } from '../../../modules/utils/echo'
include { ENSEMBL_REG_BUILD_TABIX                  } from '../../../modules/ensemblreg/build'
include { DOSAGE_SENSIVITY_DOWNLOAD                } from '../../../modules/clinicalgenome/download'
include { JVARKIT_VCFSPLICEAI                      } from '../../../modules/jvarkit/vcfspliceai'
include { REVEL_DOWNLOAD                           } from '../../../modules/revel/download'
include { HMC_DOWNLOAD                             } from '../../../modules/hmc/download'
include { DOWNLOAD_CYTOBAND                        } from '../../../modules/ucsc/download.cytobands'
include { LCR_DOWNLOAD                             } from '../../../modules/lcr/download'
include { BCFTOOLS_CLOSEST as CLOSEST_CENTROMER    } from '../../../modules/bcftools/closest'
include { JVARKIT_VCFALPHAGENOME                   } from '../../../modules/jvarkit/vcfalphagenome'
include { BCFTOOLS_NORM                            } from '../../../modules/bcftools/norm'

workflow  {
		versions = channel.empty()
		multiqc = channel.empty()
		def metadata = [id:"annot"]

		if(isBlank(params.fasta)) {
			exit(-1,"undefined --fasta")
			}
		if(isBlank(params.vcf)) {
			exit(-1,"undefined --vcf")
			}

		PREPARE_ONE_REFERENCE(
			metadata.plus(
				with_bed:true,
				with_scatter:false,
				with_complement:false
				),
			channel.fromPath("${params.fasta}").map{t->[[id:t.baseName],t]}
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
		vcf = SPLIT_N_VARIANTS.out.vcf
			.flatMap{row->flatMapByIndex(row,1)}
			.map{_meta,vcf->[[id:makeKey(vcf)],vcf]}

		

		/**
		 * setup spliceAI
		 */
		if(parseBoolean(params.with_spliceai)) {
			spliceai_snv_ch   = [[id:"spliceaisnv"],file("${params.vep_spliceai_snv}"),file("${params.vep_spliceai_snv}.tbi")];
			spliceai_indel_ch = [[id:"spliceaiindel"],file("${params.vep_spliceai_indel}"),file("${params.vep_spliceai_indel}.tbi")];
			}
		else
			{
			spliceai_snv_ch   = [[id:"nospliceaisnv"],[],[]];
			spliceai_indel_ch = [[id:"nospliceaiindel"],[],[]];
			}

		/**
		 * setup gnomad
		 */		
		if(parseBoolean(params.with_gnomad)) {
			gnomad_ch = [[id:"gnomad"],file(params.gnomad),file(params.gnomad+".tbi")];
			}
		else 
			{
			gnomad_ch = [[id:"nognomad"],[],[]];
			}
		

		/**
		 * setup loeuf
		 */				
		loeuf_ch = [
			[id:"vep_loeuf"],
			(isBlank(params.vep_loeuf)?([]):file("${params.vep_loeuf}")),
			(isBlank(params.vep_loeuf)?([]):file("${params.vep_loeuf}.tbi"))
			];

		/**
		 * NORMalize variants
		 */	
		if(parseBoolean(params.with_bcftools_norm)) {
			BCFTOOLS_NORM(
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				vcf
				)
			vcf = BCFTOOLS_NORM.out.vcf
			versions = versions.mix(BCFTOOLS_NORM.out.versions)
			}
		
		/**
		 * Call functional annotations
		 */	
		FUNCTIONAL_ANNOT_SNV(
			metadata.plus(
				with_vep: (params.vep_directory!=null && parseBoolean(params.with_vep)),
				with_snpeff : (params.snpeff_database_directory!=null && parseBoolean(params.with_snpeff)),
				with_bcftools_csq : (params.gff3!=null && parseBoolean(params.with_bcftools_csq)),
				with_filterso : (!isBlank(params.soacn) && parseBoolean(params.with_filterso)),
				with_spliceai : parseBoolean(params.with_spliceai),
				with_loeuf : (params.vep_loeuf!=null && parseBoolean(params.with_loeuf)),
				with_utr_annotator : parseBoolean(params.with_utr_annotator)
				),
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			[[id:"vepdir"],(params.vep_directory==null?([]):file( params.vep_directory))],
			channel.of([[id:"snpeff"],(params.snpeff_database_directory==null?([]):file(params.snpeff_database_directory))]),
			[[id:"gff3"],(params.gff3!=null?file(params.gff3):([])), (params.gff3!=null?file(params.gff3+".tbi"):([])) ],
			gnomad_ch,
			loeuf_ch,
			spliceai_snv_ch,
			spliceai_indel_ch,
			vcf
			)
		vcf = FUNCTIONAL_ANNOT_SNV.out.vcf
		versions = versions.mix(FUNCTIONAL_ANNOT_SNV.out.versions)
		multiqc = multiqc.mix(FUNCTIONAL_ANNOT_SNV.out.multiqc)
		
			
		if(!isBlank(params.gnomad) && parseBoolean(params.with_gnomad)) {
			JVARKIT_VCFGNOMAD(
				gnomad_ch,
				vcf
				)
			versions = versions.mix(JVARKIT_VCFGNOMAD.out.versions)
			vcf = JVARKIT_VCFGNOMAD.out.vcf
			}

		/**
		 * Apply Google Alpha Genome
		 */	
		if(parseBoolean(params.with_alphagenome) && (!isBlank(params.local_alphagenome_impact) || !isBlank(params.local_alphagenome_splicing))) {
			JVARKIT_VCFALPHAGENOME(
				[[id:"ag_impact"],file("${params.local_alphagenome_impact}"),file("${params.local_alphagenome_impact}.tbi")],
				[[id:"ag_splice"],file("${params.local_alphagenome_splicing}"),file("${params.local_alphagenome_splicing}.tbi")],
				vcf
				)
			versions = versions.mix(JVARKIT_VCFALPHAGENOME.out.versions)
			vcf = JVARKIT_VCFALPHAGENOME.out.vcf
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
		 * Add SPLICEAI
		 */
		if(parseBoolean(params.with_spliceai))  {
			JVARKIT_VCFSPLICEAI(
				spliceai_snv_ch ,
				spliceai_indel_ch ,
				vcf
				)
			vcf = JVARKIT_VCFSPLICEAI.out.vcf
			versions = versions.mix(JVARKIT_VCFSPLICEAI.out.versions)	
			}

		/**
		 * Add REVEL
		 */
		if(parseBoolean(params.with_revel))  {
			REVEL_DOWNLOAD(PREPARE_ONE_REFERENCE.out.dict)
			versions = versions.mix(REVEL_DOWNLOAD.out.versions)

			REVEL_ANNOT(
				REVEL_DOWNLOAD.out.tabix,
				REVEL_DOWNLOAD.out.headers,
				REVEL_DOWNLOAD.out.columns,
				vcf
				)
			versions = versions.mix(REVEL_ANNOT.out.versions)
			vcf = REVEL_ANNOT.out.vcf
			}
		
		/**
		 * Add HMC
		 */
		if(parseBoolean(params.with_hmc))  {
			HMC_DOWNLOAD(PREPARE_ONE_REFERENCE.out.dict)
			versions = versions.mix(HMC_DOWNLOAD.out.versions)

			HMC_ANNOT(
				HMC_DOWNLOAD.out.tabix,
				HMC_DOWNLOAD.out.headers,
				HMC_DOWNLOAD.out.columns,
				vcf
				)
			versions = versions.mix(HMC_ANNOT.out.versions)
			vcf = HMC_ANNOT.out.vcf
			}

		/**
		 * Add ALPHAMISSENSE
		 */
		if(parseBoolean(params.with_alphamissense) && params.local_alphamissense!=null ) {
			alpha_missense = [[id:"alphamissense"], file("${params.local_alphamissense}"), file("${params.local_alphamissense}.tbi") ]
			ECHO_AM_COLUMNS([id:"alphamissense_cols",here_document:true,message:"CHROM\nPOS\nREF\nALT\n-\n-\n-\n-\nAM_PATHOGENICITY max\nAM_CLASS unique"])
			ECHO_AM_HEADERS([id:"alphamissense_headers",here_document:true,message:"##INFO=<ID=AM_PATHOGENICITY,Number=1,Type=Float,Description=\"Alphamissense pathogenicity.\">\n##INFO=<ID=AM_CLASS,Number=.,Type=String,Description=\"Alphamissense  class.\">",])

			AM_ANNOT(
				alpha_missense,
				ECHO_AM_HEADERS.out.output,
				ECHO_AM_COLUMNS.out.output,
				vcf
				)
			versions = versions.mix(AM_ANNOT.out.versions)
			vcf = AM_ANNOT.out.vcf
			}
		
		/**
		 * Add primateAI
		 */
		if(parseBoolean(params.with_primateAI) && params.local_primateAI!=null) {
			primateAI = [[id:"primateAI"], file("${params.local_primateAI}"), file("${params.local_primateAI}.tbi") ]
			ECHO_PAI_COLUMNS([id:"pai_cols",here_document:true,message:"CHROM\nPOS\nREF\nALT\n-\n-\n-\n-\nPAI3D_SCORE\nPAI3D_PERCENTILE\n-\nPAI3D_PRED"])
			ECHO_PAI_HEADERS([id:"pai_headers",here_document:true,message: "##INFO=<ID=PAI3D_SCORE,Number=1,Type=Float,Description=\"PrimateAI Score.\">\n"+
				"##INFO=<ID=PAI3D_PERCENTILE,Number=1,Type=Float,Description=\"PrimateAI Percentile.\">\n"+
				"##INFO=<ID=PAI3D_PRED,Number=.,Type=String,Description=\"primateAI  prediction class.\">"]
				)

			PAI_ANNOT(
				primateAI,
				ECHO_PAI_HEADERS.out.output,
				ECHO_PAI_COLUMNS.out.output,
				vcf
				)
			versions = versions.mix(PAI_ANNOT.out.versions)
			vcf = PAI_ANNOT.out.vcf
			}

		/** add ENSEMBL REG */
		if(parseBoolean(params.with_ensembl_reg)) {
				ENSEMBL_REG_BUILD_TABIX(PREPARE_ONE_REFERENCE.out.dict)
				versions = versions.mix(ENSEMBL_REG_BUILD_TABIX.out.versions)

				ENSREG_ANNOT(
					ENSEMBL_REG_BUILD_TABIX.out.bed,
					ENSEMBL_REG_BUILD_TABIX.out.headers,
					ENSEMBL_REG_BUILD_TABIX.out.columns,
					vcf
					)
				versions = versions.mix(ENSREG_ANNOT.out.versions)
				vcf = ENSREG_ANNOT.out.vcf
			}
		/** DOSAGE SENSIBILITY */
		if(parseBoolean(params.with_dosage_sensibility)) {
			DOSAGE_SENSIVITY_DOWNLOAD(PREPARE_ONE_REFERENCE.out.dict)
			versions = versions.mix(DOSAGE_SENSIVITY_DOWNLOAD.out.versions)
			
			DOSAGE_ANNOT_HI(
				DOSAGE_SENSIVITY_DOWNLOAD.out.hi_tabix,
				DOSAGE_SENSIVITY_DOWNLOAD.out.hi_headers,
				DOSAGE_SENSIVITY_DOWNLOAD.out.hi_columns,
				vcf
				)
			versions = versions.mix(DOSAGE_ANNOT_HI.out.versions)
			vcf = DOSAGE_ANNOT_HI.out.vcf

			DOSAGE_ANNOT_TI(
				DOSAGE_SENSIVITY_DOWNLOAD.out.ti_tabix,
				DOSAGE_SENSIVITY_DOWNLOAD.out.ti_headers,
				DOSAGE_SENSIVITY_DOWNLOAD.out.ti_columns,
				vcf
				)
			versions = versions.mix(DOSAGE_ANNOT_TI.out.versions)
			vcf = DOSAGE_ANNOT_TI.out.vcf
			}
		/** distance to centromer */
		if(parseBoolean(params.with_centromer)) {
			DOWNLOAD_CYTOBAND(PREPARE_ONE_REFERENCE.out.dict)
			versions = versions.mix(DOWNLOAD_CYTOBAND.out.versions)
			
			CLOSEST_CENTROMER(
				PREPARE_ONE_REFERENCE.out.fai,
				DOWNLOAD_CYTOBAND.out.bed,
				vcf
				)
			versions = versions.mix(CLOSEST_CENTROMER.out.versions)
			vcf = CLOSEST_CENTROMER.out.vcf
			}
		
		/** low complexity regions */
		if(parseBoolean(params.with_lcr)) {
			LCR_DOWNLOAD(PREPARE_ONE_REFERENCE.out.dict)
			versions = versions.mix(LCR_DOWNLOAD.out.versions)
			
			LCR_ANNOT(
				LCR_DOWNLOAD.out.tabix,
				LCR_DOWNLOAD.out.headers,
				LCR_DOWNLOAD.out.columns,
				vcf
				)
			versions = versions.mix(LCR_ANNOT.out.versions)
			vcf = LCR_ANNOT.out.vcf
			}


		/**
		 * Index VCF
		 */
		BCFTOOLS_INDEX(vcf)
		versions = versions.mix(BCFTOOLS_INDEX.out.versions)
		vcf = BCFTOOLS_INDEX.out.vcf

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
			JVARKIT_VCF_FLATTEN(BCFTOOLS_CONCAT.out.vcf.map{m,f,_t->[m,f]})
			versions = versions.mix(JVARKIT_VCF_FLATTEN.out.versions)
			
			CONTRAST2(
				[[id:"cases"],file(params.cases)],
				[[id:"controls"],file(params.controls)],
				JVARKIT_VCF_FLATTEN.out.vcf
				)
			versions = versions.mix(CONTRAST2.out.versions)
			}

		BCFTOOLS_COUNT(BCFTOOLS_CONCAT.out.vcf.map{meta,vcf_file,_tbi->[meta,vcf_file]})
		versions = versions.mix(BCFTOOLS_COUNT.out.versions)

		vcf_for_summary = BCFTOOLS_CONCAT.out.vcf
			.join(BCFTOOLS_COUNT.out.count)
			.map{meta,vcf_file,_tbi,num->[meta.plus(count:(num as int)),vcf_file]}
			.filter{meta,_vcf->((params.max_variants_for_summary as int) < 0 || meta.count <= (params.max_variants_for_summary as int) && meta.count>0)}

		BED_FOR_HILBERT(
			vcf_for_summary
			)
		versions = versions.mix(BED_FOR_HILBERT.out.versions)

		BED_TO_HILBERT(
			PREPARE_ONE_REFERENCE.out.dict,
			BED_FOR_HILBERT.out.bed
			)
		versions = versions.mix(BED_TO_HILBERT.out.versions)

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

		 if(parseBoolean(params.with_group_by_gene)) {
			GROUP_BY_GENE(
				[[id:"cases"],(params.cases!=null?file(params.cases):([]))],
				[[id:"controls"],(params.controls!=null?file(params.controls):([]))],
				BCFTOOLS_CONCAT.out.vcf.map{m,f,_t->[m,f]}
				)
			versions = versions.mix(GROUP_BY_GENE.out.versions)
			}

		JVARKIT_VCFSTATS(
			[[id:"sample2pop"],[]],
			BCFTOOLS_CONCAT.out.vcf
			)
		versions = versions.mix(JVARKIT_VCFSTATS.out.versions)
		multiqc = multiqc.mix(JVARKIT_VCFSTATS.out.json.flatMap{t->flatMapByIndex(t,1)})

		COMPILE_VERSIONS(versions.collect())
		
		MULTIQC(
			[[id:"noconfig"],[]] ,
			multiqc
				.map{_meta,f->f}
				.mix(COMPILE_VERSIONS.out.multiqc)
				.collect()
				.map{files->[metadata,files.sort()]}
			)
	}



process BED_FOR_HILBERT {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta),path(vcf)
output:
	tuple val(meta),path("*.bed"),emit:bed
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}.vcf2bed"
"""
echo "chrom\tstart\tend\ttitle\tstyle" > out.txt
bcftools query -f '%CHROM\t%POS0\t%POS\t\t\\n' '${vcf}' >> out.txt
mv out.txt ${prefix}.bed

touch versions.yml
"""
}
