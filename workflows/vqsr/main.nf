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

// Print help message, supply typical command line usage for the pipeline
if (params.help) {
  // log.info paramsHelp("nextflow run my_pipeline --input input_file.csv")
   exit 0
}
// validate parameters
//validateParameters()

// Print summary of supplied parameters
//log.info paramsSummaryLog(workflow)

include { validateParameters                       } from 'plugin/nf-schema'
include { paramsHelp                               } from 'plugin/nf-schema'
include { paramsSummaryLog                         } from 'plugin/nf-schema'
include { samplesheetToList                        } from 'plugin/nf-schema'
include { VQSR                                     } from '../../subworkflows/vqsr'
include { MULTIQC                                  } from '../../modules/multiqc'
include { COMPILE_VERSIONS                         } from '../../modules/versions/main.nf'
include { VCF_STATS                                } from '../../subworkflows/vcfstats'
include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref'
include { VCF_INPUT                                } from '../../subworkflows/nf/vcf_input'
include { BCFTOOLS_CONCAT_NAIVE                    } from '../../modules/bcftools/concat.naive'


workflow {
		versions = channel.empty()
		multiqc = channel.empty()

		def metadata = [  id: "vqsr"  ]
		
		if(params.fasta==null) {
			exit(-1,"--fasta undefined")
			}
		if(params.vcf==null) {
			exit(-1,"--vcf undefined")
			}
		if(isBlank(params.recal_snps_args)) {
			exit(-1,"--recal_snps_args undefined")
			}
		if(isBlank(params.recal_indels_args)) {
			exit(-1,"--recal_indels_args undefined")
			}
		/**
		 * prepare FASTA reference 
		 */
		PREPARE_ONE_REFERENCE(
			metadata.plus(skip_scatter:true),
			channel.fromPath(params.fasta)
				.map{f->[[id:f.baseName],f]}
			)
		versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

		/**
		 * prepare dbsnp
		 */
		def dbsnp  = [[id:"npdbsnp"], [] , [] ] 
		if(params.dbsnp!=null) {
			dbsnp  = [[id:"dbsnp"], file("${params.dbsnp}") , file("${params.dbsnp}.tbi") ] 
			}

		/**
		 * prepare VCF inputs :VCF may be composed of multiple VCFs (one per contig)
		 */
		VCF_INPUT(metadata.plus([
			path: params.vcf,
			arg_name: "vcf",
			require_index : true,
			required: true,
			unique : false
			]))
		versions = versions.mix(VCF_INPUT.out.versions)

		
	
		VQSR(
			metadata,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			dbsnp,
			VCF_INPUT.out.vcf
			)
		versions = versions.mix(VQSR.out.versions)
		multiqc = versions.mix(VQSR.out.multiqc)

		//give all same id for concatenation
		out_vcf = VQSR.out.vcf.map{meta,vcf,tbi->[[id:metadata.id]/* do not use plus()*/,vcf,tbi]}



		if(parseBoolean(params.concat_by_contigs)) {
			to_merge = out_vcf.flatMap{meta,vcf,tbi->[
					[[id:meta.contig],vcf],
					[[id:meta.contig],tbi]
					]}
				.groupTuple()
				.map{meta,files->[meta,files.sort()]}
			}
		else
			{
			to_merge = out_vcf.map{_meta,vcf,tbi->[vcf,tbi]}
				.flatMap()
				.collect()
				.map{files->[metadata,files.sort()]}
			}

	/* use gatk, not bcf to make aware of dictionary */
	BCFTOOLS_CONCAT_NAIVE(to_merge)
	versions = versions.mix(BCFTOOLS_CONCAT_NAIVE.out.versions)
	out_vcf = BCFTOOLS_CONCAT_NAIVE.out.vcf

		
	if(parseBoolean(params.with_stats)) {
		
		def gtf    = [metadata, file(params.gtf), file(params.gtf+".tbi") ]
		
		def gff3    = [metadata, file(params.gff3), file(params.gff3+".tbi") ]


		VCF_STATS(
				metadata,
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				PREPARE_ONE_REFERENCE.out.dict,
				channel.of(gtf),
				channel.of(gff3),
				[[id:"noped"],[]],
				[[id:"nogroup2sample"],[]],
				[[id:"nobed"],[]],
				out_vcf
				)
		versions = versions.mix(VCF_STATS.out.versions)
		multiqc = versions.mix(VCF_STATS.out.multiqc)
		}

	if(parseBoolean(params.with_multiqc)) {
		COMPILE_VERSIONS(versions.collect())
		multiqc = multiqc.mix(COMPILE_VERSIONS.out.multiqc)

		MULTIQC(multiqc.map{_meta,f1->f1}.collect().map{f2->[[id:"vqsr"],f2]})
		}

	runOnComplete(workflow)
	}
