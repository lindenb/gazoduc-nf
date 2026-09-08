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
include { BCFTOOLS_SORT as BCFTOOLS_SORT1          } from '../../modules/bcftools/sort' 
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX1        } from '../../modules/bcftools/index' 
include { JVARKIT_VCFGNOMADSV                      } from '../../modules/jvarkit/vcfgnomadsv'
include { JVARKIT_VCFFILTERJDK                     } from '../../modules/jvarkit/vcffilterjdk'
include { GTF_ANNOTATION                           } from '../../modules/gtf/annot1'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { JVARKIT_SVLEN                            } from '../../modules/jvarkit/svlen'

workflow ANNOTATION {
take:
    metadata
    _fasta
    fai
    _dict
    gnomad_sv
    gtf
    jvarkit_filter
    vcf_ch
main:
    versions = channel.empty()



	/**
	 *
	 * FILTER WITH GNOMAD_SV
	 *
	 */
	if(parseBoolean(metadata.with_gnomad_sv)) {
		JVARKIT_VCFGNOMADSV(
				gnomad_sv,
				vcf_ch
				)
		versions = versions.mix(JVARKIT_VCFGNOMADSV.out.versions)
		vcf_ch = JVARKIT_VCFGNOMADSV.out.vcf
		}
	
	/**
	 *
	 * ANNOT_WITH_GTF
	 *
	 */
	if(parseBoolean(metadata.with_gtf)) {
		GTF_ANNOTATION(
				fai,
				gtf,
				[[id:"nogeneofinterest"],[]],
				vcf_ch
				)
		versions = versions.mix(GTF_ANNOTATION.out.versions)
		vcf_ch = GTF_ANNOTATION.out.vcf
		}
	
	/**
	 * ADD SVLEN
	 */
	JVARKIT_SVLEN(vcf_ch)
	versions = versions.mix(JVARKIT_SVLEN.out.versions)
	vcf_ch = JVARKIT_SVLEN.out.vcf

	/**
	 *
	 * FILTER WITH JVARKIT if code was provided
	 *
	 */
	if(parseBoolean(metadata.with_jvarkit_filter)) {
		JVARKIT_VCFFILTERJDK(
			jvarkit_filter,
			[[id:"no_ped"],[]],
			vcf_ch
			)
		versions = versions.mix(JVARKIT_VCFFILTERJDK.out.versions)
		vcf_ch = JVARKIT_VCFFILTERJDK.out.vcf
		}
	
	


	BCFTOOLS_SORT1(vcf_ch)
	versions = versions.mix(BCFTOOLS_SORT1.out.versions)
	BCFTOOLS_INDEX1(BCFTOOLS_SORT1.out.vcf)
	versions = versions.mix(BCFTOOLS_INDEX1.out.versions)

	vcf_ch = BCFTOOLS_INDEX1.out.vcf

	
emit:
    vcf = vcf_ch
    versions
}
