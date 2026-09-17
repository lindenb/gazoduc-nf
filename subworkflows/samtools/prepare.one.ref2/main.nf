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
include { SAMTOOLS_DICT         } from '../../../modules/samtools/dict'
include { SAMTOOLS_FAIDX        } from '../../../modules/samtools/faidx'
include { FAI2BED               } from '../../../modules/samtools/fai2bed'
include { SCATTER_TO_BED        } from '../../../subworkflows/gatk/scatterintervals2bed'
include { BEDTOOLS_COMPLEMENT   } from '../../../modules/bedtools/complement'
include { FAI_TO_BUILD          } from '../../../modules/samtools/fai2build'
include { parseBoolean          } from '../../../modules/utils/functions'

/**
 * from a FASTA Channel, create fai, dict, scatter (bed for ACGT bases only )
 */
workflow PREPARE_ONE_REFERENCE {
take:
	metadata
	fasta //meta,fasta
main:
	versions = channel.empty()

	fasta.count().filter{c->c!=1L}
		.subscribe{_meta,_f->error("PREPARE_ONE_REFERENCE expected only one ref.")}
	
	fasta.filter{_meta,f->!f.exists()}
		.subscribe{_meta,f->error("fasta file ${f} doesn't exists.")}

	fasta.filter{_meta,f->!f.name.matches(".*\\.(fasta|fa|fna)")}
		.subscribe{_meta,f->error("fasta file ${f} has a wrong extension '.(fasta|fa|fna)'")}

	if(metadata.with_bed==null) {
		error("PREPARE_ONE_REFERENCE undefined metadata.with_bed")
		}

	if(metadata.with_scatter==null) {
		error("PREPARE_ONE_REFERENCE undefined metadata.with_scatter")
		}

	fai0_ch = fasta
		.map{meta,fa->[meta,fa,file("${fa}.fai")]}
		.branch{_meta,_fa,fai->
			exists : fai.exists()
			must_build: true
			}

	/* branch fai doesn't exists */
	SAMTOOLS_FAIDX(fai0_ch.must_build.map{meta,fa,_fai->[meta,fa]})
	versions = versions.mix(SAMTOOLS_FAIDX.out.versions)

	fai_ch = SAMTOOLS_FAIDX.out.fai
		.mix(fai0_ch.exists.map{meta,_fa,fai->[meta,fai]})

	/** guess genome properties */
	FAI_TO_BUILD(fai_ch)
	versions = versions.mix(FAI_TO_BUILD.out.versions)

	build_ch  = FAI_TO_BUILD.out.csv
		.map{_meta,f->f}
		.splitCsv(header:true,sep:',')
		.map{row->[row.id,row]}

	/** fill fasta properties with geome properties */
	fasta = fasta
		.map{meta1,fa->[meta1.id,meta1,fa]}
		.join(build_ch)
		.map{_id,meta1,fa,meta2->[meta1.plus(meta2),fa]}
		
	/** fill fai properties with geome properties */
	fai =fai_ch
		.map{meta1,fai->[meta1.id,meta1,fai]}
		.join(build_ch)
		.map{_id,meta1,fai,meta2->[meta1.plus(meta2),fai]}

	/* make dictionary file if needed */
	dict0_ch = fasta
		.map{meta,fa->[meta,fa,file("${fa.toRealPath().toString().replaceAll("\\.(fasta|fa|fna)\$",".dict")}")]}
		.branch{_meta,_fasta,dict->
			exists : dict.exists()
			must_build: true
			}

	SAMTOOLS_DICT(dict0_ch.must_build.map{meta,fa,_dict->[meta,fa]})
	versions = versions.mix(SAMTOOLS_DICT.out.versions)

	dict_ch = SAMTOOLS_DICT.out.dict
		.mix(dict0_ch.exists.map{meta,_fa,dict->[meta,dict]})


	fasta_fai_ch = fasta.join(fai)
	fasta_fai_dict_ch = fasta_fai_ch.join(dict_ch)

	if(parseBoolean(metadata.with_bed)) {
		/** generate bed from fai */
		FAI2BED(fai)
		versions = versions.mix(FAI2BED.out.versions)
		fai2bed_ch = FAI2BED.out.bed.toList().map{L->L[0]}
		}
	else
		{
		fai2bed_ch = channel.empty()
		}

	complement_bed = channel.empty()

	
	if(parseBoolean(metadata.with_scatter)) {

		dispatch_ch = fasta_fai_dict_ch
			.multiMap{meta,fa,faidx,dict->
				ch_fa   : [meta,fa]
				ch_fai  : [meta,faidx]
				ch_dict : [meta,dict]
				}


		SCATTER_TO_BED(
			metadata,
			dispatch_ch.ch_fa,
			dispatch_ch.ch_fai,
			dispatch_ch.ch_dict
			)
		versions = versions.mix(SCATTER_TO_BED.out.versions)
		scatter_bed = SCATTER_TO_BED.out.bed.toList().map{L->L[0]}

		if(metadata.with_complement==null) {
			error("PREPARE_ONE_REFERENCE undefined metadata.with_complement")
			}


		if(parseBoolean(metadata.with_complement)) {
			dispatch_ch = fai.join(SCATTER_TO_BED.out.bed)
				.multiMap{_id,meta,faidx,bed->
					fai: [meta,faidx]
					bed:  [meta,bed]
				}
			BEDTOOLS_COMPLEMENT(
				dispatch_ch.fai,
				dispatch_ch.bed
				)
			complement_bed = BEDTOOLS_COMPLEMENT.out.bed.toList().map{L->L[0]}
			versions = versions.mix(BEDTOOLS_COMPLEMENT.out.versions)
			}
		}
	else
		{
		scatter_bed = channel.empty()
		}

	fasta = fasta.toList().map{L->L[0]}
	fai = fai.toList().map{L->L[0]}
	dict_ch = dict_ch.toList().map{L->L[0]}
emit:
	versions
	fasta
	fai
	fasta_fai=fasta_fai_ch.toList().map{L->L[0]}
	fasta_fai_dict = fasta_fai_dict_ch.toList().map{L->L[0]}
	multiqc = channel.empty()
	dict = dict_ch
	fai2bed = fai2bed_ch
	scatter_bed
	complement_bed
}

