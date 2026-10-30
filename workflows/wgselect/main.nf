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


include { validateParameters                                      } from 'plugin/nf-schema'
include { paramsHelp                                              } from 'plugin/nf-schema'
include { paramsSummaryLog                                        } from 'plugin/nf-schema'
include { parseBoolean                                            } from '../../modules/utils/functions.nf'
include { flatMapByIndex                                          } from '../../modules/utils/functions.nf'
include { makeKey                                                 } from '../../modules/utils/functions.nf'
include { runOnComplete                                           } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                                   } from '../../subworkflows/samtools/prepare.one.ref2'
include { BEDTOOLS_INTERSECT as BEDTOOLS_INTERSECT1               } from '../../modules/bedtools/intersect' 
include { BEDTOOLS_INTERSECT as BEDTOOLS_INTERSECT2               } from '../../modules/bedtools/intersect' 
include { PREPARE_USER_BED                                        } from '../../subworkflows/bedtools/prepare.user.bed'
include { ENCODE_BLACKLIST                                        } from '../../modules/encode/blacklist' 
include { BEDTOOLS_SUBTRACT as BEDTOOLS_SUBTRACT1                 } from '../../modules/bedtools/subtract'
include { BEDTOOLS_CONCAT                                         } from '../../modules/bedtools/concat' 
include { VCF_INPUT                                               } from '../../subworkflows/nf/vcf_input'
include { VCF_STATS as VCF_STATS_AFTER                            } from '../../subworkflows/vcfstats'
include { WGSELECT                                                } from '../../modules/wgselect'
include { SNPEFF_DOWNLOAD                                         } from '../../modules/snpeff/download'
include { BCFTOOLS_CONCAT_NAIVE                                   } from '../../modules/bcftools/concat.naive'
include { MULTIQC as MQC1                                         } from '../../modules/multiqc'
include { MULTIQC as MQC2                                         } from '../../modules/multiqc'
include { JVARKIT_MULTIQCPOSTPROC                                 } from '../../modules/jvarkit/multiqcpostproc'
include { JVARKIT_VCF_FLATTEN                                     } from '../../modules/jvarkit/vcfflatten'
include { JVARKIT_VCFSTATS                                        } from '../../modules/jvarkit/vcfstats'
include { BCFTOOLS_CONTRAST                                       } from '../../modules/bcftools/contrast'
include { BCFTOOLS_QUERY as EXTRACT_TO_QQMAN                      } from '../../modules/bcftools/query'
include { BCFTOOLS_QUERY as BCFTOOLS_GET_METHOD                   } from '../../modules/bcftools/query'
include { VCF_TO_BED                                              } from '../../modules/bcftools/vcf2bed'
include { QQMAN                                                   } from '../../modules/qqman'
include { SPLIT_BED_PER_CHROMOSOME as SPLIT_BED_PER_CHROMOSOME1   } from '../../modules/bed/splitchr'
include { JVARKIT_VCF_TO_INTERVALS                                } from '../../modules/jvarkit/vcf2intervals'
include { LINUX_SPLIT as LINUX_SPLIT_FOR_BED                      } from '../../modules/utils/linuxsplit'
include { LCR_DOWNLOAD                                            } from '../../modules/lcr/download'
include { PANMASK_DOWNLOAD                                        } from '../../modules/panmask/download'
include { SIMPLE_REPEATS_DOWNLOAD                                 } from '../../modules/ucsc/simplerepeats/download'


workflow {
	
	if( params.help ) {
		log.info(paramsHelp())
		exit 0
		} 
	else {
		// Print summary of supplied parameters
		log.info paramsSummaryLog(workflow)
		}

	
		
	versions = channel.empty()
	multiqc  = channel.empty()
	metadata = [id:"wgselect"]
	
	if(params.vcf==null) {
		exit(-1,"undefined --vcf")
		}
	if(params.fasta==null) {
		exit(-1,"undefined --fasta")
		}
	

  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
	PREPARE_ONE_REFERENCE(
			metadata.plus([
				with_bed:true,
				with_scatter:true,
				with_complement:true
				]),
			channel.of(params.fasta)
				.map{f->file(f)}
				.map{f->[[id:f.baseName],f]}
			)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

	if(params.cases==null) {
		cases_ch = [[id:"no_cases"],[]]
		log.warn("undefined --cases")
		}
	else{
		cases_ch = [[id:"cases"],file(params.cases)]
		}

	if(params.controls==null) {
		controls_ch = [[id:"controls"],[]]
		log.warn("undefined --controls")
		}
	else{
		controls_ch = [[id:"controls"],file(params.controls)]
		}



	/***************************************************
	*
	*  MAKE BED
	*
	*/
	if(params.bed==null) {
		bed_input_ch = PREPARE_ONE_REFERENCE.out.scatter_bed
		}
	else
		{
		BEDTOOLS_INTERSECT1(
			PREPARE_ONE_REFERENCE.out.fai,
			 channel.of("${params.bed}")
			 	.map{bed->file(bed)}
				.map{bed->[[id:"${bed.baseName}"],bed]}
				.combine(PREPARE_ONE_REFERENCE.out.scatter_bed)
				.map{meta1,bed1,_meta2,bed2->[meta1,bed1,bed2]}
			)
		versions = versions.mix(BEDTOOLS_INTERSECT1.out.versions)
		bed_input_ch = BEDTOOLS_INTERSECT1.out.bed
		}
	bed_input0_ch = bed_input_ch.toSortedList().map{array->array[0]}
	bed_input_ch = bed_input0_ch
	
	black_list_bed_ch = [[id:"noblacklist"],[]]
	if(parseBoolean(params.with_encode_blacklist) || parseBoolean(params.with_lcr) || parseBoolean(params.with_panmask) || parseBoolean(params.with_simple_repeats)) {
		concat_exclude_bed_ch = channel.empty()

		if(parseBoolean(params.with_encode_blacklist)) {
			/***************************************************
			*
			* Download encode black list
			*
			*/
			ENCODE_BLACKLIST(PREPARE_ONE_REFERENCE.out.dict)
			versions = versions.mix(ENCODE_BLACKLIST.out.versions)
			concat_exclude_bed_ch =concat_exclude_bed_ch.mix(ENCODE_BLACKLIST.out.bed)
			}
		
		if(parseBoolean(params.with_lcr)) {
			/***************************************************
			*
			* Download Low complexity regions
			*
			*/
			LCR_DOWNLOAD(PREPARE_ONE_REFERENCE.out.dict)
			versions = versions.mix(LCR_DOWNLOAD.out.versions)
			concat_exclude_bed_ch =concat_exclude_bed_ch.mix(LCR_DOWNLOAD.out.tabix.map{meta,bed,_tbi->[meta,bed]})
			}
		
		if(parseBoolean(params.with_panmask)) {
			/***************************************************
			*
			* Download PANMASK: Panmask provides a list of hard regions for short-read variant calling against the human genome GRCh38
			*
			*/
			PANMASK_DOWNLOAD(PREPARE_ONE_REFERENCE.out.fai)
			versions = versions.mix(PANMASK_DOWNLOAD.out.versions)
			concat_exclude_bed_ch =concat_exclude_bed_ch.mix(PANMASK_DOWNLOAD.out.tabix.map{meta,bed,_tbi->[meta,bed]})
			}

		if(parseBoolean(params.with_simple_repeats)) {
			/***************************************************
			*
			* Download UCSC simple repeats
			*
			*/
			SIMPLE_REPEATS_DOWNLOAD(PREPARE_ONE_REFERENCE.out.dict)
			versions = versions.mix(SIMPLE_REPEATS_DOWNLOAD.out.versions)
			concat_exclude_bed_ch =concat_exclude_bed_ch.mix(SIMPLE_REPEATS_DOWNLOAD.out.tabix.map{meta,bed,_tbi->[meta,bed]})
			}


		/** concatenate LCR and Encode blacklist */
		BEDTOOLS_CONCAT(
			concat_exclude_bed_ch
				.map{_meta,bed->bed}
				.collect()
				.map{files->[[id:"blacklist_exclude_bed"],files.sort()]}
			)
		versions = versions.mix(BEDTOOLS_CONCAT.out.versions)
		black_list_bed_ch = BEDTOOLS_CONCAT.out.bed

		BEDTOOLS_SUBTRACT1(bed_input_ch.combine(BEDTOOLS_CONCAT.out.bed).map{meta1,bed1,_meta2,bed2->[meta1,bed1,bed2]})
		versions = versions.mix(BEDTOOLS_SUBTRACT1.out.versions)
		bed_input_ch = BEDTOOLS_SUBTRACT1.out.bed.first()
		}

	/***************************************************
	*
	* VCF input
	*
	*/
	VCF_INPUT(metadata.plus([
		path: params.vcf,
		arg_name: "vcf",
		require_index : true,
		required: true,
		unique : false
		]))
	versions = versions.mix(VCF_INPUT.out.versions)


	vcf_ch = VCF_INPUT.out.vcf
		.map{meta,vcf,tbi->[meta.plus(id:makeKey(vcf)),vcf,tbi]}

	/** find chromosomes in bed */
	VCF_TO_BED(vcf_ch)
	versions = versions.mix(VCF_TO_BED.out.versions)
	
	/** add 'contig' in meta of vcfs */
	vcf_contig_ch = VCF_TO_BED.out.bed
		.splitCsv(header:false,sep:'\t') // limit to one row per bed 
		.map{meta,row->[meta,row[0]]}//extract first column (chromosome)
		.combine(vcf_ch)
		.filter{meta1,_contig,meta2,_vcf,_tbi->meta1.id==meta2.id}
		.map{_meta1,chrom,meta2,vcf,tbi->[meta2.plus(contig:chrom,id:"${meta2.id}.${chrom}"),vcf,tbi]}


	/** split each chromosome for each bed */
	SPLIT_BED_PER_CHROMOSOME1(bed_input_ch)
	versions = versions.mix(SPLIT_BED_PER_CHROMOSOME1.out.versions)

	/* join each bed to the original vcf, group by contig */
	dispatch1_ch = SPLIT_BED_PER_CHROMOSOME1.out.beds
		.flatMap{row->flatMapByIndex(row,1)}
		.map{meta,bed->[meta.plus([id:makeKey(bed)]),bed]}
		.map{meta,bed->[meta,bed,bed]} //duplicated bed to save chromosome in splitCsv
		.splitCsv(header:false,sep:'\t',limit:1) // limit to one row per bed 
		.map{meta,bed_line,bed->[meta.plus([contig:bed_line[0]]),bed]}
		.combine(vcf_contig_ch)
		.filter{meta1,_bedfile,meta2,_vcffile,_tbi->meta1.contig == meta2.contig}
		.multiMap{meta1,bedfile,meta,vcffile,tbi->
			bed: [meta1,bedfile]
			vcf: [meta.plus([contig:meta1.contig]),vcffile,tbi]
		}

	/* take each vcf for each contig.bed and extract intervals as bed */
	JVARKIT_VCF_TO_INTERVALS(
		dispatch1_ch.bed,
		dispatch1_ch.vcf
		)
	versions = versions.mix(JVARKIT_VCF_TO_INTERVALS.out.versions)

	/** one line per BED */
	LINUX_SPLIT_FOR_BED(JVARKIT_VCF_TO_INTERVALS.out.bed)
	versions = versions.mix(LINUX_SPLIT_FOR_BED.out.versions)
	
	/*
	we need to get intersect with original bed
	jvarkit vcf2interval : ===================================
	original bed         : ======       ===           ========
	*/
	BEDTOOLS_INTERSECT2(
			PREPARE_ONE_REFERENCE.out.fai,
			LINUX_SPLIT_FOR_BED.out.output
				.flatMap{row->flatMapByIndex(row,1)}
				.combine(bed_input_ch)
				.map{meta1,bed1,_meta2,bed2->[meta1,bed1,bed2]}
			)
	versions = versions.mix(BEDTOOLS_INTERSECT2.out.versions)
	bed_input_ch = BEDTOOLS_INTERSECT2.out.bed

	/* join chunck of bed to it's original vcf */
	vcfs = bed_input_ch
		.combine(vcf_contig_ch)
		.filter{meta1,_bed,meta2,_vcf,_tbi->meta1.id==meta2.id}
		.map{meta1,bed,meta,vcffile,tbi->[meta.plus(contig:meta1.contig,id:makeKey([vcffile,bed])),vcffile,tbi,bed]}
	

	if(params.gnomad==null) {
		gnomad_vcf = [[id:"nognomad"],[],[]]
		}
	else
		{
		gnomad_vcf = [[id:"gnomad"],file("${params.gnomad}"),file("${params.gnomad}.tbi")]
		}
	
	SNPEFF_DOWNLOAD(
		PREPARE_ONE_REFERENCE.out.fai
			.map{meta,_fai->[meta,file(params.snpeff_database_directory)]}
		)
	versions = versions.mix(SNPEFF_DOWNLOAD.out.versions)


	if(params.gatk_hard_filters_arguments==null) {
		apply_hard_filters_arguments = [[id:"nogatkhardfilters"],[]]
		}
	else
		{
		apply_hard_filters_arguments = [[id:"gatkhardfilters"],file(params.gatk_hard_filters_arguments)]
		}

	cadd_ch = [[id:"nocadd"],[],[]]
	
	if(params.mappability_bigwig==null) {
		mappability = [[id:"nomappability"],[]]
		}
	else
		{
		mappability = [[id:"mappability"],file("${params.mappability_bigwig}")]
		}

	if(params.exclude_samples==null) {
		exclude_samples =  [[id:"no_exclude_samples"],[]]
	} else {
		exclude_samples =  [[id:"exclude_samples"],file("${params.no_exclude_samples}")]
	}

	if( parseBoolean(params.with_alphamissense) && params.local_alphamissense!=null) {
		alphamissense =  [[id:"alphamissense"],file("${params.local_alphamissense}"),file("${params.local_alphamissense}.tbi")]
		}
	else
		{
		alphamissense =  [[id:"noalphamissense"],[],[]]
		}
	
	if( parseBoolean(params.with_phyloPBigWig) && params.local_phyloPBigWig!=null) {
		phyloPBigWig = [[id:"phylopbigwig"],file("${params.local_phyloPBigWig}")]
		}
	else
		{
		phyloPBigWig = [[id:"nophylopbigwig"],[]]
		}
		
	WGSELECT(
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		gnomad_vcf,
		SNPEFF_DOWNLOAD.out.database,
		cadd_ch,
		mappability,
		black_list_bed_ch,
		apply_hard_filters_arguments,
		[[id:"filterjdk"],(params.filterjdk_code==null?([]):file(params.filterjdk_code))],
		exclude_samples,
		cases_ch,
		controls_ch,
		alphamissense,
		phyloPBigWig,
		vcfs
		)
	versions = versions.mix(WGSELECT.out.versions)

	DIGEST_VARIANT_LIST(
		WGSELECT.out.variants_list
			.map{_meta,f->f}
			.collect()
			.map{files->[[id:"wgselect"],files.sort()]}
		)


	vcfs = WGSELECT.out.vcf
	
	if(parseBoolean(params.group_by_contig)) {
		vcfs = vcfs.map{meta,vcf_file,tbi->[ [id:"${meta.contig}"],vcf_file,tbi]}
		}
	else
		{
		vcfs = vcfs.map{_meta,vcf_file,tbi->[[id:"wgselect"],vcf_file,tbi]}
		}

	
	BCFTOOLS_CONCAT_NAIVE(
		vcfs
			.map{meta,vcf_file,tbi->[meta,[vcf_file,tbi]]}
			.groupTuple()
			.map{meta,array->[meta,array.flatten().sort()]}
		)
	versions = versions.mix(BCFTOOLS_CONCAT_NAIVE.out.versions)
	
	vcfs = BCFTOOLS_CONCAT_NAIVE.out.vcf.mix(BCFTOOLS_CONCAT_NAIVE.out.bcf)

	/**
	 * run BCFTOOLS_CONTRAST to get a quick burden
	 */
	if(params.cases!=null && params.controls!=null && parseBoolean(params.with_contrast)) {
		JVARKIT_VCF_FLATTEN(vcfs.map{meta,vcf_file,_tbi->[meta,vcf_file]} )
		versions = versions.mix(JVARKIT_VCF_FLATTEN.out.versions)

		BCFTOOLS_CONTRAST(
			cases_ch,
			controls_ch,
			JVARKIT_VCF_FLATTEN.out.vcf
			)
		versions = versions.mix(BCFTOOLS_CONTRAST.out.versions)

		/** extract distinct methods from vcfflatten */
		BCFTOOLS_GET_METHOD(BCFTOOLS_CONTRAST.out.vcf)
		versions = versions.mix(BCFTOOLS_GET_METHOD.out.versions)

		/** extract CHROM/POS/P_VALUE for each method */
		EXTRACT_TO_QQMAN(
			BCFTOOLS_GET_METHOD.out.output
				.map{_meta,file->file}
				.splitText()
				.map{s->s.trim()}
				.filter{m->m!="FLATTEN_VARIANT"}
				.combine(BCFTOOLS_CONTRAST.out.vcf)
				.map{method_gene,meta,vcf_file->[meta.plus(title:method_gene, method:method_gene,id:meta.id+"."+method_gene.replaceAll("[^A-Za-z0-9_]+","_")),vcf_file]}
			)
		versions = versions.mix(EXTRACT_TO_QQMAN.out.versions)

		QQMAN(EXTRACT_TO_QQMAN.out.output)
		versions = versions.mix(QQMAN.out.versions)
		multiqc = multiqc.mix(QQMAN.out.manhattan)
		multiqc = multiqc.mix(QQMAN.out.qqplot)
		}
	
	MAKE_PEDIGREE(cases_ch,controls_ch)
	versions = versions.mix(MAKE_PEDIGREE.out.versions)

	if(parseBoolean(params.with_stats)) {
		def gtf    = [[id:"gtf"], file(params.gtf), file(params.gtf+".tbi") ]
		def gff3    = [[id:"gff3"], file(params.gff3), file(params.gff3+".tbi") ]


		VCF_STATS_AFTER(
			metadata.plus(
				with_bcftools_stats  : true,
				gatk_denovo : false,
				ad_ratio : true
			),
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			channel.of(gtf),
			channel.of(gff3),
			MAKE_PEDIGREE.out.pedigree.ifEmpty([[id:"nopedigree"],[]]),
			MAKE_PEDIGREE.out.sample2pop.ifEmpty([[id:"nogroup2sample"],[]]),
			bed_input0_ch,
			vcfs
			)
		versions = versions.mix(VCF_STATS_AFTER.out.versions)
		multiqc = multiqc.mix(VCF_STATS_AFTER.out.multiqc)

		
		JVARKIT_VCFSTATS(
			MAKE_PEDIGREE.out.sample2pop.ifEmpty([[id:"nogroup2sample"],[]]),
			vcfs
			)
		versions = versions.mix(JVARKIT_VCFSTATS.out.versions)
		multiqc = multiqc.mix(JVARKIT_VCFSTATS.out.json.flatMap{_meta,json->json}.map{json->[[id:"${json.name}"],json]})
		}
	
	if(parseBoolean(params.with_multiqc)) {
		MQC1(
			[[id:"no_mqc_config"],[]],
			multiqc.map{_meta,f->f}.collect().map{files->[metadata,files.sort()]}
			)
		
		JVARKIT_MULTIQCPOSTPROC(
			MAKE_PEDIGREE.out.sample2pop,
			[[id:"nocustom"],[]],
			MQC1.out.datadir
			)
		
		MQC2(
			[[id:"no_mqc_config"],[]],
			JVARKIT_MULTIQCPOSTPROC.out.json.map{_meta,f->f}.collect().map{files->[metadata.plus(id:"perpop"),files.sort()]}
			)
		}
	runOnComplete(workflow)
	}
	

process MAKE_PEDIGREE {
label "process_single"
input:
	tuple val(meta1),path(cases)
	tuple val(meta2),path(controls)
output:
	tuple val(meta1),path("*.ped"),optional:true,emit:pedigree
	tuple val(meta1),path("*.tsv"),optional:true,emit:sample2pop
	path("versions.yml"),emit:versions
script:
"""
mkdir -p TMP
if ${(cases?true:false) && (controls?true:false)}
then
	sort "${cases}" |uniq > TMP/cases.txt
	sort "${controls}" |uniq > TMP/controls.txt
	awk -F '\t' '{printf("%s\t%s\t0\t0\t0\tcase\\n",\$1,\$1);}' TMP/cases.txt >  TMP/pedigree.ped
	awk -F '\t' '{printf("%s\t%s\t0\t0\t0\tcontrol\\n",\$1,\$1);}' TMP/controls.txt >> TMP/pedigree.ped
	
	
	awk -F '\t' '{printf("%s\tcase\\n",\$1);}' TMP/cases.txt >  TMP/sample2pop.tsv
	awk -F '\t' '{printf("%s\tcontrol\\n",\$1);}' TMP/controls.txt >> TMP/sample2pop.tsv

	mv TMP/pedigree.ped ./
	mv TMP/sample2pop.tsv ./
fi
touch versions.yml
"""
stub:
"""
touch versions.yml
"""
}



process DIGEST_VARIANT_LIST {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
        tuple val(meta),path("DIR/*")
output:
        tuple val(meta),path("*.tsv"),emit:tsv
script:
        def prefix = task.ext.prefix?:"${meta.id}.digest_variants_count"
"""

echo "#FILTER\tIN\tOUT\tDIFF" > "${prefix}.tsv"
        
find DIR -type l -name "*.gz" -exec gunzip -c '{}' ';' |\\
	cut -f 1-4 |\\
	awk -v OFS='\t' '{print \$0,NR}' |\\
	sort -S ${task.memory.kilo / 2} -T . -t '\t' -k1,1 |\\
	datamash -g 1 sum 2 sum 3 sum 4 min 5 |\\
	sort -S ${task.memory.kilo / 2} -T . -t '\t' -k5,5g |\\
	cut -f 1-4 >> ${prefix}.tsv
        	
"""
stub:
def prefix = task.ext.prefix?:"${meta.id}"
"""
touch ${prefix}.count.tsv
"""
}
