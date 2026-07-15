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
include { PREPARE_ONE_REFERENCE               } from '../../subworkflows/samtools/prepare.one.ref'
include { META_TO_BAMS                        } from '../../subworkflows/samtools/meta2bams1'
include { isBlank                             } from '../../modules/utils/functions.nf'
include { runOnComplete                       } from '../../modules/utils/functions.nf'
include { EXPANSION_HUNTER                    } from '../../subworkflows/expansion.hunter'
include { XHUNTER_DOWNLOAD_CATALOG            } from '../../modules/expansion.hunter/download.catalog'
include { COMPILE_VERSIONS                    } from '../../modules/versions'
include { DOWNLOAD_EXOMISER                   } from '../../modules/exomiser/download'
//include { APPLY_EXOMISER                      } from '../../modules/exomiser/apply'
//include { VCF_INPUT                           } from '../../subworkflows/nf/vcf_input'

workflow {
	def metadata =[
		id: "exomiser"
		]
    versions = channel.empty()
	multiqc =  channel.empty()

	if(params.fasta==null) {
		log.warn("--fasta missing")
		exit -1
		}
	/*if(params.vcf==null) {
		log.warn("--vcf missing")
		exit -1
		}*/
    PREPARE_ONE_REFERENCE(
			metadata.plus( skip_scatter : true ),
			channel.fromPath(params.fasta).map{f->[[id:f.baseName],f]}
			)
  	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

    DOWNLOAD_EXOMISER(PREPARE_ONE_REFERENCE.out.dict)
    versions = versions.mix(DOWNLOAD_EXOMISER.out.versions)


	/***************************************************
	*
	* VCF input
	*
	
	VCF_INPUT(metadata.plus([
			path: params.vcf,
			arg_name: "vcf",
			require_index : true,
			required: true,
			unique : false
			]))
	versions = versions.mix(VCF_INPUT.out.versions)

	vcf = VCF_INPUT.out.vcf
			.map{meta,vcf,_tbi->[meta.plus(id:vcf.toRealPath().toString().md5()),vcf]}

	PREPARE_ANALYSIS(
		DOWNLOAD_EXOMISER.out.database,
		DOWNLOAD_EXOMISER.out.phenotype,
		vcf
		)

	APPLY_EXOMISER(
		DOWNLOAD_EXOMISER.out.database,
		DOWNLOAD_EXOMISER.out.phenotype,
		DOWNLOAD_EXOMISER.out.exomiser,

		)
*/
    }

