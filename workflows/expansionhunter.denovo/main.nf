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


include { PREPARE_ONE_REFERENCE               } from '../../subworkflows/samtools/prepare.one.ref'
include { META_TO_BAMS                        } from '../../subworkflows/samtools/meta2bams1'
include { isBlank                             } from '../../modules/utils/functions.nf'
include { runOnComplete                       } from '../../modules/utils/functions.nf'
include { EXPANSION_HUNTER_DE_NOVO            } from '../../subworkflows/expansion.hunter/denovo'
include { READ_SAMPLESHEET                    } from '../../subworkflows/nf/read_samplesheet'
include { QQMAN                               } from '../../modules/qqman'
include { MULTIQC                             } from '../../modules/multiqc'
include { COMPILE_VERSIONS                    } from '../../modules/versions/main.nf'





workflow {
	def metadata =[
		id:"xhunterdenovo"
		]
	versions = channel.empty()
	multiqc = channel.empty()
	
	if(params.fasta==null) {
		exit(-1,"undefined --fasta");
		}
	if(params.samplesheet==null) {
		exit(-1,"undefined --samplesheet");
		}

	PREPARE_ONE_REFERENCE(
		metadata.plus([skip_scatter:true]),
		channel.fromPath("${params.fasta}")
			.map{f->[[id:f.baseName],f]}
		)
    versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

	/* read samplesheet */
	READ_SAMPLESHEET(
        [arg_name:"samplesheet"],
        params.samplesheet
        )
	versions = versions.mix(READ_SAMPLESHEET.out.versions)

	ch1 = READ_SAMPLESHEET.out.samplesheet

	ch1.filter{meta->meta.status=="case"}
		.count()
		.filter{c->c==0}
		.subscribe{_row->exit(-1,"no status=case for ${params.samplesheet}")}
	
	ch1.filter{meta->meta.status=="control"}
		.count()
		.filter{c->c==0}
		.subscribe{_row->exit(-1,"no status=control for ${params.samplesheet}")}


	ch1.filter{meta->isBlank(meta.status) || !meta.status.matches("case|control")}
		.subscribe{row->exit(-1,"no/invalid status defined for ${row}")}
	
	META_TO_BAMS(
		metadata,
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		ch1
		)
  	versions = versions.mix(META_TO_BAMS.out.versions)

	EXPANSION_HUNTER_DE_NOVO(
		metadata,
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		META_TO_BAMS.out.bams
		)
	versions = versions.mix(EXPANSION_HUNTER_DE_NOVO.out.versions)
	
	QQMAN(
		EXPANSION_HUNTER_DE_NOVO.out.tsv
			.filter{meta,_f->meta.method=="locus"}
		)
	versions = versions.mix(QQMAN.out.versions)
	multiqc = multiqc.mix(QQMAN.out.manhattan)
	multiqc = multiqc.mix(QQMAN.out.qqplot)

	COMPILE_VERSIONS(versions.collect())

		
	
	MULTIQC(
			[[id:"no_mqc_config"],[]],
			multiqc
			.map{_meta,f->f}
			.mix(COMPILE_VERSIONS.out.multiqc)
			.collect()
			.map{files->[metadata,files.sort()]}
			)

	runOnComplete(workflow);
	}
