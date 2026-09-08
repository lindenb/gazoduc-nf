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
include { DELLY_GENOTYPE                    } from '../../subworkflows/delly2/genotype'
include { JVARKIT_VCFFILTERJDK             } from '../../modules/jvarkit/vcffilterjdk'
include { BCFTOOLS_VIEW as BCTOOLS_VIEW_REMOVE_GT        } from '../../modules/bcftools/view'
include { BCFTOOLS_SORT as BCFTOOLS_SORT1  } from '../../modules/bcftools/sort'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX1   } from '../../modules/bcftools/index'
include { BCFTOOLS_SORT as BCFTOOLS_SORT2  } from '../../modules/bcftools/sort'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX2} from '../../modules/bcftools/index'
include { BCFTOOLS_CONCAT                  } from '../../modules/bcftools/concat3'
include { VCF_TO_BED                       } from '../../modules/bcftools/vcf2bed2'
include { BED_CLUSTER                      } from '../../modules/jvarkit/bedcluster'
include { BEDTOOLS_SLOP                    } from '../../modules/bedtools/slop'
include { BEDTOOLS_MERGE as BEDTOOLS_MERGE1} from '../../modules/bedtools/merge'
include { BEDTOOLS_MERGE as BEDTOOLS_MERGE2} from '../../modules/bedtools/merge'
include { parseBoolean                     } from '../../modules/utils/functions.nf'
include { BCFTOOLS_COUNT                   } from '../../modules/bcftools/count'
include { NOT_EMPTY_VCF                    } from '../../modules/bcftools/notempty'


workflow ULTRA_RARES_ITERATION {
take:
	metadata
	fasta
	fai
	dict
	genotype_vcf //[meta,vcf,tbi]
	jvarkit_filter // [meta,filter]
	exclude_bed_ch
	bams_ch
main:
	versions = channel.empty()
	multiqc = channel.empty()

	/** remove genotype for genotype_vcf */
	BCTOOLS_VIEW_REMOVE_GT(
		[[id:"nobed"],[]],
		[[id:"nosamples"],[]],
		genotype_vcf.map{meta,vcf,tbi->[meta.plus(id:"${metadata.id}.genotyped"),vcf,tbi]}
		)
	versions = versions.mix(BCTOOLS_VIEW_REMOVE_GT.out.versions)

	/* index and sort */
	BCFTOOLS_SORT1(BCTOOLS_VIEW_REMOVE_GT.out.vcf)
	versions = versions.mix(BCFTOOLS_SORT1.out.versions)

	BCFTOOLS_INDEX1(BCFTOOLS_SORT1.out.vcf)
	versions = versions.mix(BCFTOOLS_INDEX1.out.versions)


	DELLY_GENOTYPE(
		metadata,
		fasta,
		fai,
		dict,
		BCFTOOLS_INDEX1.out.vcf, // meta,vcf,tbi
		exclude_bed_ch, //meta,bed
		bams_ch //
		)
	multiqc = multiqc.mix(DELLY_GENOTYPE.out.multiqc)
	versions = versions.mix(DELLY_GENOTYPE.out.versions)
	vcf_ch = DELLY_GENOTYPE.out.vcf
	

	if(parseBoolean(metadata.with_jvarkit_filter)) {

		vcf_ch =vcf_ch.map{meta,vcf,_tbi->[meta,vcf]}

		JVARKIT_VCFFILTERJDK(
			jvarkit_filter,
			[[id:"no_ped"],[]],
			vcf_ch
			)
		versions = versions.mix(JVARKIT_VCFFILTERJDK.out.versions)
		vcf_ch = JVARKIT_VCFFILTERJDK.out.vcf
		

		/* index and sort */
		BCFTOOLS_SORT2(vcf_ch)
		versions = versions.mix(BCFTOOLS_SORT2.out.versions)

		BCFTOOLS_INDEX2(BCFTOOLS_SORT2.out.vcf)
		versions = versions.mix(BCFTOOLS_INDEX2.out.versions)

		vcf_ch= BCFTOOLS_INDEX2.out.vcf
		}
	/** just count the number of variants */
	BCFTOOLS_COUNT(vcf_ch.map{meta,vcf,_tbi->[meta,vcf]})
	versions = versions.mix(BCFTOOLS_COUNT.out.versions)
	BCFTOOLS_COUNT.out.count.subscribe{meta,num->
		println("${meta.id} N=:${num}");
		}	

	NOT_EMPTY_VCF(vcf_ch)
	versions = versions.mix(NOT_EMPTY_VCF.out.versions)
	vcf_ch = NOT_EMPTY_VCF.out.vcf
		.filter{_meta,_vcf,_tbi,msg->!(msg=="EMPTY")}
		.map{meta,vcf,tbi,_msg->[meta,vcf,tbi]}

emit:
	count = BCFTOOLS_COUNT.out.count
    versions
	multiqc
	vcf = vcf_ch
}


