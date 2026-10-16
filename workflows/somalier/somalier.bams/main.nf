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

//include { validateParameters; paramsHelp; paramsSummaryLog; samplesheetToList } from 'plugin/nf-schema'







include { SOMALIER_BAMS                 } from  '../../../subworkflows/somalier/bams'
include { MULTIQC                       } from '../../../subworkflows/multiqc'
include { PREPARE_ONE_REFERENCE         } from '../../../subworkflows/samtools/prepare.one.ref2'
include { assertKeyExistsAndNotEmpty    } from '../../../modules/utils/functions.nf'
include { runOnComplete                 } from '../../../modules/utils/functions.nf'
include { isBlank                       } from '../../../modules/utils/functions.nf'
include { parseBoolean                  } from '../../../modules/utils/functions.nf'
include { META_TO_PED                   } from '../../../subworkflows/pedigree/meta2ped'
include { SOMALIER_FIND_SITES           } from '../../../modules/somalier/find.sites'
include { READ_SAMPLESHEET              } from '../../../subworkflows/nf/read_samplesheet'
include { META_TO_BAMS                  } from '../../../subworkflows/samtools/meta2bams2'




workflow {
// Print help message, supply typical command line usage for the pipeline
if (params.help) {
   //log.info paramsHelp("nextflow run my_pipeline --input input_file.csv")
   exit 0
}
// validate parameters
//validateParameters()

// Print summary of supplied parameters
//log.info paramsSummaryLog(workflow)
	if(isBlank(params.fasta)) {
		exit(-1,"undefined fasta")
		}
	if(isBlank(params.samplesheet)) {
		exit(-1,"undefined samplesheet")
		}

	def versions = channel.empty()
	def multiqc = channel.empty()
	def metadata= [
		id: "somalier"
		]
	
	
	PREPARE_ONE_REFERENCE(
		metadata.plus([
			with_scatter:false,
			with_complement:false,
			with_bed: false
			]), 
		channel.of(params.fasta)
			.map{f->file(f)}
			.map{f->[[id:f.baseName],f]}
		)
    versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

	READ_SAMPLESHEET(
        [arg_name:"samplesheet"],
        params.samplesheet
        ).samplesheet
    versions = versions.mix(READ_SAMPLESHEET.out.versions)


    META_TO_BAMS(
        metadata ,
        PREPARE_ONE_REFERENCE.out.fasta,
        PREPARE_ONE_REFERENCE.out.fai,
        PREPARE_ONE_REFERENCE.out.dict,
        READ_SAMPLESHEET.out.samplesheet
        )
    versions = versions.mix(META_TO_BAMS.out.versions)

	/**
	 * PEDIGREE
	 */
	META_TO_PED(
		metadata,
		channel.empty(),
		META_TO_BAMS.out.bams.map{meta,_bam,_bai,_fa,_fai,_dict->meta}
		)
    versions = versions.mix(META_TO_PED.out.versions)
		
	if(params.pedigree==null) {
		pedigree = META_TO_PED.out.pedigree_gatk
		}
	else
		{
		pedigree = channel.of([[id:"pedigree"],file("${params.pedigree}")] )
		}
	
	/**
	 * SITES
	 */
	if(params.population_vcf!=null) {
		SOMALIER_FIND_SITES([
			metadata,
			file("${params.population_vcf}"),
			file("${params.population_vcf}.tbi")
			])
		versions = versions.mix(SOMALIER_FIND_SITES.out.versions)
		sites = SOMALIER_FIND_SITES.out.vcf
		}	
	else if(params.user_sites!=null) {
		sites = channel.of([metadata,file("${params.user_sites}"),file("${params.user_sites}.tbi")])
		}
	else
		{
		sites = channel.empty()
		}

	/**
	 * APPLY SOMALIER
	 */
	SOMALIER_BAMS(
		metadata.plus([
			with_ab_plot:true
			]),
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		META_TO_BAMS.out.bams,
		pedigree,
		sites
		)
	versions = versions.mix(SOMALIER_BAMS.out.versions)
	multiqc = multiqc.mix(SOMALIER_BAMS.out.multiqc)

	/**
	 * MULTIQC
	 */
	if(parseBoolean(params.with_multiqc)) {
	
		MULTIQC(
			metadata.plus("id":"somalier"),
			META_TO_PED.out.sample2collection,
			versions,
			[[id:"no_mqc_config"],[]],
			multiqc
			)
		}

	runOnComplete(workflow)
	}


