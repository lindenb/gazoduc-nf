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
include {SMOOVE_CALL                        } from '../../modules/smoove/call'
include {SMOOVE_MERGE                       } from '../../modules/smoove/merge'
include {SMOOVE_GENOTYPE                    } from '../../modules/smoove/genotype'
include {SMOOVE_PASTE                       } from '../../modules/smoove/paste'

workflow SMOOVE {
	take:
		metadata
		fasta
		fai
		dict
		exclude_bed
		bams
	main:

		versions = channel.empty()

        /* if there is no meta.status, treat everyone as case */
        bams_status_ch = bams
			.map{meta,bam,bai->[
				(meta.status ?meta : meta.plus([status:"case"])),
				bam,
				bai
				]}
			.branch{meta,_bam,_bai->
				controls :meta.status && meta.status == "control"
				cases : true
				}


		SMOOVE_CALL(
			fasta,
			fai,
			exclude_bed,
			bams_status_ch.cases
			)
		versions = versions.mix(SMOOVE_CALL.out.versions)
	

		ch1 = SMOOVE_CALL.out.vcf
				.flatMap{_meta,vcf,tbi->[vcf,tbi]}
				.collect()
				.map{t->[metadata,t.sort()]}

		
		SMOOVE_MERGE(
			fasta,
			fai,
			ch1
			)

		versions = versions.mix(SMOOVE_MERGE.out.versions)	
		

		SMOOVE_GENOTYPE(
			fasta,
			fai,
			SMOOVE_MERGE.out.vcf,
			bams
			)

		versions = versions.mix(SMOOVE_GENOTYPE.out.versions)

		SMOOVE_PASTE(fasta,fai,dict,SMOOVE_GENOTYPE.out.vcf
			.flatMap{_meta,vcf,tbi->[vcf,tbi]}
			.collect()
			.map{t->[metadata,t.sort()]}
		)
		versions = versions.mix(SMOOVE_PASTE.out.versions)
	
	emit:
		versions
		vcf = SMOOVE_PASTE.out.vcf
		multiq=channel.empty()
	}

