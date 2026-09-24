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

/**

Takes a mapped set of BAM or CRAM files and remap them on a new reference

*/


include { runOnComplete                          } from '../../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                  } from '../../../subworkflows/samtools/prepare.one.ref2'
include { READ_SAMPLESHEET                       } from '../../../subworkflows/nf/read_samplesheet'
include { META_TO_BAMS                           } from '../../../subworkflows/samtools/meta2bams2'





workflow {
    versions = channel.empty()
    multiqc = channel.empty()
    
    metadata= [id:"remap"]


	if(params.fasta==null) {
		exit(-1,"undefined --fasta");
		}
    
	if(params.samplesheet==null) {
		exit(-1,"undefined --samplesheet");
		}
    
    PREPARE_ONE_REFERENCE(
   		metadata.plus(
			with_bed :false,
			with_scatter:  isBlank(params.bed)
			),
   		channel.of("${params.fasta}")
			.map{f->file(f,checkIfExists:true)}
			.map{f->[[id:f.baseName],file(f)]}
   		)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

    READ_SAMPLESHEET(
			[arg_name:"samplesheet"],
			"${params.samplesheet}"
			)
	versions = versions.mix(READ_SAMPLESHEET.out.versions)

	META_TO_BAMS(
			metadata ,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
            PREPARE_ONE_REFERENCE.out.dict,
			SAMPLESHEET_TRUTH.out.samplesheet
			)
	versions = versions.mix(META_TO_BAMS.out.versions)
    

    runOnComplete(workflow);
    }



