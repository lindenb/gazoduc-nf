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

include { runOnComplete                             } from '../../modules/utils/functions.nf'
include { isBlank                                   } from '../../modules/utils/functions.nf'
include { parseBoolean                              } from '../../modules/utils/functions.nf'
include { BAM_QC                                    } from '../../subworkflows/bamqc'
include { PREPARE_ONE_REFERENCE                     } from '../../subworkflows/samtools/prepare.one.ref2'
include { PREPARE_USER_BED                          } from '../../subworkflows/bedtools/prepare.user.bed'
include { MULTIQC                                   } from '../../modules/multiqc'
include { COMPILE_VERSIONS                          } from '../../modules/versions'
include { META_TO_BAMS                              } from '../../subworkflows/samtools/meta2bams1'
include { READ_SAMPLESHEET                          } from '../../subworkflows/nf/read_samplesheet'

// validate parameters


workflow {
	versions = channel.empty()
	multiqc = channel.empty()


	if(params.samplesheet==null) {
		exit(-1,"undefined --samplesheet");
		}
	if(params.fasta==null) {
		exit(-1,"undefined --fasta");
		}

	
		
    def metadata = [
      id: "bamstats"
      ]
  

  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
	PREPARE_ONE_REFERENCE(
			metadata.plus([
			with_bed: false,
			with_scatter : true,
			with_complement: false
			]),        
		channel.fromPath("${params.fasta}")
				.map{f->[[id:"${f.baseName}"],f]}
		)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)
	
  /***************************************************
   *
   *  BED OF INTEREST
   *
   */
	if(isBlank(params.bed)) {
		bed= PREPARE_ONE_REFERENCE.out.scatter_bed
	} else {
		PREPARE_USER_BED(
			metadata.plus(with_intersect:true),
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			PREPARE_ONE_REFERENCE.out.scatter_bed,
			channel.of([[id:file("${params.bed}").baseName],file(params.bed)])
			)
		bed = PREPARE_USER_BED.out.bed.toSortedList().map{a->a[0]}
		}

   /*
   *
   * read samplesheet
   */
	READ_SAMPLESHEET(
			metadata.plus([arg_name:"samplesheet"]),
			params.samplesheet
			)

	META_TO_BAMS(
		metadata,
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		READ_SAMPLESHEET.out.samplesheet
		)
	versions = versions.mix(META_TO_BAMS.out.versions)



	BAM_QC(
		metadata.plus(
			with_mosdepth: parseBoolean(params.with_mosdepth),
			with_samtools_stats: parseBoolean(params.with_samtools_stats),
			with_samtools_idxstats: parseBoolean(params.with_samtools_idxstats),
			with_samtools_flagstats: parseBoolean(params.with_samtools_flagstats),
			with_collect_metrics: parseBoolean(params.with_collect_metrics),
			with_depth_outliers: parseBoolean(params.with_depth_outliers),
			with_wgs_coverage_plotter : parseBoolean(params.with_wgs_coverage_plotter)
			),
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		bed,
		META_TO_BAMS.out.bams
		)
	versions = versions.mix(BAM_QC.out.versions)
	multiqc  = multiqc.mix(BAM_QC.out.multiqc)


	COMPILE_VERSIONS(versions.collect().map{t->t.sort()})
	
	MULTIQC(
		[[id:"noconfig"],[]],
		multiqc
			.map{_meta,f->f}
			.mix(COMPILE_VERSIONS.out.multiqc)
			.collect()
			.map{files->[metadata,files.sort()]}
		)
	
	runOnComplete(workflow)

}




