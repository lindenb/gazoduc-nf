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
include { isBlank       } from '../../modules/utils/functions.nf'
include { verify        } from '../../modules/utils/functions.nf'
include { parseBoolean  } from '../../modules/utils/functions.nf'
include { jvarkitJar    } from '../../../modules/utils/functions.nf'

process WGSELECT {
label "process_single"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
tag "${meta.id}"
afterScript "rm -rf TMP"
input:
	tuple val(meta1 ), path(fasta)
	tuple val(meta2 ), path(fai)
	tuple val(meta3 ), path(dict)
	tuple val(meta4 ), path(gnomad),path(gnomad_tbi)
	tuple val(meta5 ), path(snpEffDir),path(snpeff_dbname)
	tuple val(meta6 ), path(cadd_tabix),path(cadd_tbi)
	tuple val(meta7 ), path(mapability_bigwig)
	tuple val(meta8 ), path(blacklisted) //bed
	tuple val(meta9 ), path(apply_hard_filters_arguments)
	tuple val(meta10), path(filterjdk_code)
	tuple val(meta11), path(exclude_samples)
	tuple val(meta12), path(cases)
	tuple val(meta13), path(controls)
	tuple val(meta14), path(alphamissense_tabix),path(alphamissense_tabix_tbi)
	tuple val(meta15), path(phyloPBigWig)
	tuple val(meta  ), path(vcf),path(vcfidx),path(bed)
	
output:
	tuple val(meta),path("*.bcf"),path("*.bcf.csi"), optional:true, emit: vcf
	tuple val(meta),path("*variant_list.txt.gz"), optional:true,emit:variants_list
	path("versions.yml"),emit:versions
script:
	def max_alleles_count = (task.ext.max_alleles_count?:3) as int
	def polyx = ((task.ext.polyx?:10) as int)
	def gnomadPop = (task.ext.gnomadPop?:"AF_nfe")
	def gnomadAF = ((task.ext.gnomadAF?:0.01) as double)
	def soacn = (task.ext.soacn?: "") // please setup in config like SO:0001629,SO:0001818
	def exclude_soacn = task.ext.exclude_soacn?:""
	def inverse_so = parseBoolean(task.ext.inverse_so?:false)
	def f_missing = (task.ext.f_missing?:0.01) as double
	
	def with_homvar = (task.ext.with_homvar?:true) as boolean
	def max_maf = ((task.ext.max_maf?:0.1) as double)
	def fisherh = ((task.ext.fisherh?:0.05) as double)
	def minDP= ((task.ext.minDP?:20) as int)
	def maxDP= ((task.ext.maxDP?:100) as int)
	def lowGQ =( (task.ext.lowGQ?:70) as int)
	// def hwe = ((task.ext.hwe?:0.000000000000001) as double)
	def minGQsingleton = ((task.ext.minGQsingleton?:99) as int)
	def minRatioSingleton  = ((task.ext.minRatioSingleton?:0.2) as double)
	def cadd_phred = ((task.ext.cadd_phred?:-1.0) as double)
	// filters like --apply-filters 'PASS,.'
	def args1 = task.ext.args1?:""
	def with_count = parseBoolean(task.ext.with_count?:false)
	def with_contrast  = parseBoolean(task.ext.with_contrast?:true)
	def jvm = task.ext.jvm?:" -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP"
	def prefix = task.ext.prefix?:"${meta.id}${bed?".${bed.name}":""}.wgselect"
	def with_gnomad_filtered_out = parseBoolean(task.ext.with_gnomad_filtered_out?:true)
	def rename_contigs = parseBoolean(task.ext.rename_contigs?:false)
	def jvarkit = "java ${jvm} -jar ${jvarkitJar()}"
	def id_format = task.ext.id_format?:"+'%VKX'"
	def with_setid = parseBoolean(task.ext.with_setid?:!isBlank(id_format))
	def filterjdk_args = task.ext.filterjdk_args?:""
	def with_norm =  parseBoolean(task.ext.with_norm?:true)
	/** alpha missense */
	def alphamissense_treshold = ((task.ext.alphamissense_treshold?:-1) as double)
	def with_alphamissense = parseBoolean(task.ext.with_alphamissense?:true)
	def phyloP_treshold = ((task.ext.phyloP_treshold?:-1) as double)
	def with_phyloPBigWig = parseBoolean(task.ext.with_phyloPBigWig?:true)
	def args_vcfgnomad = task.ext.args_vcfgnomad?:""
"""
hostname 1>&2
set -x
mkdir -p TMP
touch TMP/variant_list.txt


	function countIt {
		if ${with_count} ; then
			echo -n "\$1\t" >> TMP/variant_list.txt
			bcftools query -f '%CHROM:%POS:%REF:%ALT\\n' "\$2" | sed 's/^chr//' | LC_ALL=C sort -S ${task.memory.kilo} -T . | uniq  > TMP/tmp.A.txt
			bcftools query -f '%CHROM:%POS:%REF:%ALT\\n' "\$3" | sed 's/^chr//' | LC_ALL=C sort -S ${task.memory.kilo} -T . | uniq  > TMP/tmp.B.txt
			LC_ALL=C comm -23 TMP/tmp.A.txt TMP/tmp.B.txt > TMP/tmp.C.txt
			cat TMP/tmp.A.txt | wc -l | tr "\\n" "\t" >> TMP/variant_list.txt
			cat TMP/tmp.B.txt | wc -l | tr "\\n" "\t" >> TMP/variant_list.txt
			cat TMP/tmp.C.txt | wc -l | tr "\\n" "\t" >> TMP/variant_list.txt
			cat TMP/tmp.C.txt | paste -d ';' -s >> TMP/variant_list.txt
			rm TMP/tmp.A.txt TMP/tmp.B.txt TMP/tmp.C.txt
		else
			echo -n "COUNT : \$1 : " 1>&2 && bcftools query -f '\\n' "\$3" |wc -l  1>&2
		fi
	}

	bcftools query -l "${vcf}" | sort | uniq > TMP/samples.in.vcf.txt
	cp TMP/samples.in.vcf.txt TMP/samples.filtered.txt

	# sample to exclude ?
	if ${exclude_samples?true:false} && test -s "${exclude_samples}"
	then
		comm -1 -2 \\
			<(sort  TMP/samples.in.vcf.txt ) \\
			<(sort  "${exclude_samples}" | grep -v '^#' | grep -v '^\$' ) > TMP/samples.filtered.txt
	fi



	## Extract case/controls from pedigree
	if ${(cases?true:false) && (controls?true:false)}
	then
		


		sort "${cases}" |uniq > TMP/cases.txt
		sort "${controls}" |uniq > TMP/controls.txt

		comm -12 TMP/cases.txt TMP/samples.filtered.txt > TMP/jeter.txt
		mv TMP/jeter.txt TMP/cases.txt

		# the following test fails if there is no common sample in cases and VCF
		test -s TMP/cases.txt

		comm -12 TMP/controls.txt TMP/samples.filtered.txt > TMP/jeter.txt
		mv TMP/jeter.txt TMP/controls.txt

		# the following test fails if there is no common sample in controls and VCF
		test -s TMP/controls.txt

		awk -F '\t' '{printf("%s\t%s\t0\t0\t0\tcase\\n",\$1,\$1);}' TMP/cases.txt >  TMP/pedigree.ped
		awk -F '\t' '{printf("%s\t%s\t0\t0\t0\tcontrol\\n",\$1,\$1);}' TMP/controls.txt >> TMP/pedigree.ped
	fi

	# blacklisted region overlapping #####################################################################"
	if ${(blacklisted?true:false) && (bed?true:false)}
	then
		bedtools intersect -a "${bed}" -b "${blacklisted}" -nonamecheck > TMP/jeter.blacklisted.bed
	fi

	# prevent empty blacklisted file
	if [ ! -s TMP/jeter.blacklisted.bed ] ; then
		tail -1 "${fai}" | awk '{printf("%s\t0\t1\\n",\$1);}' > TMP/jeter.blacklisted.bed
	fi
	
	
	# extract variants  ######################################################################################
	bcftools view ${(bed?true:false)?"--regions-file \"${bed}\"":""} -O u -o TMP/jeter1.bcf "${vcf}"

	
	if ${with_count} ; then
		bcftools query -f '.\\n' TMP/jeter1.bcf | awk 'END{printf("initial\t%d\t%d\t0\t\\n",NR,NR);}' >> TMP/variant_list.txt
	fi

	# extra filter like apply-filters '.,PASS' ?
	if ${!isBlank(args1)}
	then
		bcftools view ${args1} -O b -o TMP/jeter2.bcf TMP/jeter1.bcf
	        countIt "filter1" TMP/jeter1.bcf TMP/jeter2.bcf
        	mv -v TMP/jeter2.bcf TMP/jeter1.bcf
	fi



	# gatk hard filtering #############################################################
	if ${apply_hard_filters_arguments?true:false} ; then
		## conflic betwen java for jvarkit and gatk "Duplicate cpuset controllers detected" on stdout
		bcftools view -O z -o TMP/jeter1.vcf.gz TMP/jeter1.bcf
		bcftools index -f -t TMP/jeter1.vcf.gz

		gatk --java-options "${jvm}" VariantFiltration \\
	        	${bed?"-L \"${bed}\"":""} \\
		        -V 'TMP/jeter1.vcf.gz' \\
	        	-R '${fasta}' \\
		        -O TMP/jeter2.vcf.gz \\
        		--arguments_file "${apply_hard_filters_arguments}"

		bcftools view --apply-filters 'PASS,.'  -O b -o TMP/jeter1.bcf TMP/jeter2.vcf.gz
		countIt "gatkHardFilters" TMP/jeter1.vcf.gz TMP/jeter2.vcf.gz

		rm TMP/jeter2.vcf.gz TMP/jeter2.vcf.gz.tbi TMP/jeter1.vcf.gz TMP/jeter1.vcf.gz.tbi
		
	fi


	# min max alleles  ############################################################################
	bcftools view  -m2 -M ${max_alleles_count} -O u -o TMP/jeter2.bcf  TMP/jeter1.bcf
	countIt "too_many_alts" TMP/jeter1.bcf TMP/jeter2.bcf
	mv TMP/jeter2.bcf TMP/jeter1.bcf



	# remove in blacklisted regions ############################################################################
	bcftools view  --targets-overlap 2 \\
		--targets-file ^TMP/jeter.blacklisted.bed \\
		-O u -o TMP/jeter2.bcf TMP/jeter1.bcf
	countIt "blackListedRegions" TMP/jeter1.bcf TMP/jeter2.bcf
	mv TMP/jeter2.bcf TMP/jeter1.bcf
	

	# remove all annotations ################################################################################
	bcftools annotate --force \\
		-x '^INFO/AC,INFO/AN,FILTER' \\
		-O u -o TMP/jeter2.bcf TMP/jeter1.bcf
	countIt "annotateX" TMP/jeter1.bcf TMP/jeter2.bcf
	mv TMP/jeter2.bcf TMP/jeter1.bcf


	# could happen that some variant are discarded here: saw some gatk4 variants where *NO* genotype was called. #############################
	if test -s TMP/cases.txt || test -s TMP/controls.txt ; then
		cat TMP/cases.txt TMP/controls.txt | sort -T TMP | uniq > TMP/jeter.samples
		bcftools view \\
			--trim-alt-alleles \\
			--samples-file 'TMP/jeter.samples' \\
			-O u -o TMP/jeter2.bcf TMP/jeter1.bcf
		rm TMP/jeter.samples
		countIt "samples" TMP/jeter1.bcf TMP/jeter2.bcf
		mv TMP/jeter2.bcf TMP/jeter1.bcf
	fi


	## too many no-call ("genotyping rate" >= 95%) #################################################
	bcftools view -i 'CHROM=="Y" || CHROM=="chrY" ||  F_MISSING < ${f_missing}' -O b -o TMP/jeter2.bcf TMP/jeter1.bcf
	countIt "F_MISSING_${f_missing}" TMP/jeter1.bcf TMP/jeter2.bcf
	mv TMP/jeter2.bcf TMP/jeter1.bcf

	
	## sex et homvar (1 homvar and 0 het) ################################################################
	if ${with_homvar == true } ; then
		bcftools view -O v -o TMP/jeter2.vcf TMP/jeter1.bcf
		${jvarkit} vcfpar TMP/jeter2.vcf > TMP/jeter1.vcf
		bcftools view -e 'INFO/SEX=0 &&  COUNT(GT="RA")==0 && COUNT(GT="AA")>0' -O u -o TMP/jeter2.bcf TMP/jeter1.vcf
		countIt "homvar" TMP/jeter1.bcf TMP/jeter2.bcf
		mv TMP/jeter2.bcf TMP/jeter1.bcf
		rm TMP/jeter1.vcf TMP/jeter2.vcf

	fi

	# split multiallelic #################################################################################""
	if ${with_norm == true  && (max_alleles_count as int) != 2 }
	then

		bcftools norm -f "${fasta}" --old-rec-tag MULTIALLELIC --multiallelics -both  -O u -o TMP/jeter2.bcf TMP/jeter1.bcf
		countIt "norm" TMP/jeter1.bcf TMP/jeter2.bcf
		mv TMP/jeter2.bcf TMP/jeter1.bcf
	fi



	# ignore spanning deletions #################################################################
	bcftools view -O v TMP/jeter1.bcf |\\
	 	awk -F '\t' '(\$0 ~ /^#/ || \$5!="*")'  |\\
		bcftools view  --trim-unseen-allele  -O v -o TMP/jeter2.vcf

	countIt "spandel" TMP/jeter1.bcf TMP/jeter2.vcf
	rm TMP/jeter1.bcf
	mv TMP/jeter2.vcf TMP/jeter1.vcf

	# force recalculation of AF/AC/AN #########################################################
	bcftools  +fill-tags -O v -o TMP/jeter2.vcf TMP/jeter1.vcf -- -t  AN,AC,AF,AC_Hom,AC_Het,AC_Hemi,NS
	countIt "filltags" TMP/jeter1.vcf TMP/jeter2.vcf
	mv TMP/jeter2.vcf TMP/jeter1.vcf

	# not in pedigree ###########################################################################
	bcftools view -i 'AC[*]>0' -O v -o TMP/jeter2.vcf TMP/jeter1.vcf

	countIt "AC_GT_0" TMP/jeter1.vcf TMP/jeter2.vcf
	mv TMP/jeter2.vcf TMP/jeter1.vcf


	## polyx ###################################################################################


	if ${ (polyx as int) > 1 } ; then
		echo "##show me vcf" 1>&2
		head TMP/jeter1.vcf  1>&2

		${jvarkit} vcfpolyx -R "${fasta}" --tag POLYX -n "${polyx}" TMP/jeter1.vcf |\\
		bcftools view -e 'FILTER~"POLYX_ge_${polyx}"' > TMP/jeter2.vcf
		countIt "polyx${polyx}" TMP/jeter1.vcf TMP/jeter2.vcf

		mv TMP/jeter2.vcf TMP/jeter1.vcf
	fi
	
	## CADD ######################################################################################


	if ${(cadd_tabix?true:false) && (cadd_phred as double) > 0}  ; then
        	${jvarkit} vcfcadd \
			--tabix "${cadd_tabix}" TMP/jeter1.vcf > TMP/jeter2.vcf
	      	mv TMP/jeter2.vcf TMP/jeter1.vcf
		
		bcftools view -e 'INFO/CADD_PHRED < ${cadd_phred as double}' -O v -o TMP/jeter2.vcf TMP/jeter1.vcf

		countIt "CADD" TMP/jeter1.vcf TMP/jeter2.vcf
	      	mv TMP/jeter2.vcf TMP/jeter1.vcf

	fi


	# test MAF
	
	if ${max_maf>=0} && test -s TMP/pedigree.ped ; then
		${jvarkit} vcfburdenmaf \
			--pedigree TMP/pedigree.ped --prefix "" --min-maf 0  --max-maf "${max_maf}"  TMP/jeter1.vcf   > TMP/jeter2.vcf
		countIt "MAF" TMP/jeter1.vcf TMP/jeter2.vcf
		mv TMP/jeter2.vcf TMP/jeter1.vcf

	fi

	# fisher per variant
	if ${fisherh >= 0.0} && test -s TMP/pedigree.ped ; then
		${jvarkit} vcfburdenfisherh --filter '' \\
			--pedigree TMP/pedigree.ped \\
			--min-fisher "${fisherh}"  TMP/jeter1.vcf   > TMP/jeter2.vcf
		countIt "fisherH" TMP/jeter1.vcf TMP/jeter2.vcf
		mv TMP/jeter2.vcf TMP/jeter1.vcf
		bcftools annotate -x 'FILTER/CTRL_CASE_RATIO' TMP/jeter1.vcf > TMP/jeter2.vcf
		mv TMP/jeter2.vcf TMP/jeter1.vcf

	fi

	# low or high DP

cat << __EOF__ > TMP/jeter.code
final double dp= variant.getGenotypes()
	.stream().
	filter(G->G.isCalled() && G.hasDP())
	.mapToInt(G->G.getDP())
	.average()
	.orElse(${minDP});

return dp>=${minDP} && dp<=${maxDP};
__EOF__

	${jvarkit} vcffilterjdk --nocode  -f TMP/jeter.code  TMP/jeter1.vcf > TMP/jeter2.vcf
	countIt "lowDP" TMP/jeter1.vcf TMP/jeter2.vcf
	mv TMP/jeter2.vcf TMP/jeter1.vcf

	# custom vcffilterjdk
	if ${filterjdk_code?true:false}
	then
		${jvarkit} vcffilterjdk --nocode  ${filterjdk_args} -f '${filterjdk_code}' TMP/jeter1.vcf > TMP/jeter2.vcf

		countIt "filterjdk" TMP/jeter1.vcf TMP/jeter2.vcf
		mv TMP/jeter2.vcf TMP/jeter1.vcf
	fi


	# all genotypes with ALT must have GQ >= 'x'

	if [ "${lowGQ}" -gt 0 ] ; then
		## low GQ all genotypes carrying a ALT must be GQ > 'x'
		${jvarkit} vcffilterjdk --nocode  -e 'return variant.getGenotypes().stream().filter(g->g.isCalled() && !g.isHomRef() && g.hasGQ()).allMatch(g->g.getGQ()>=${lowGQ});' TMP/jeter1.vcf > TMP/jeter2.vcf
		countIt "lowGQ${lowGQ}" TMP/jeter1.vcf TMP/jeter2.vcf
		mv TMP/jeter2.vcf TMP/jeter1.vcf

	fi

	## singleton

cat << __EOF__ > TMP/jeter.code
Genotype singleton=null;
for(final Genotype g: variant.getGenotypes()) {
	if(g.hasAltAllele()) {
		if(singleton!=null) return true;
		singleton=g;
		}
	}
if(singleton!=null)  {
	if(singleton.isFiltered()) return false;
	if(singleton.isHet() && singleton.hasGQ() && singleton.getGQ()<${minGQsingleton}) return false;
	if(singleton.hasAD() && singleton.isHet() && singleton.getAD().length==2) {
		final int array[]=singleton.getAD();
		final double t = (double)(array[0]+array[1]);
		if(t> 0.0 ) {
			final double r= array[1]/t;
			if(r< ${minRatioSingleton} || r>(1.0 - ${minRatioSingleton})) return false;
			if(singleton.hasDP() && t < (double)singleton.getDP()) {
				if( t / singleton.getDP() < 0.9) return false;
				}
			}
		}
	}
return true;
__EOF__

	${jvarkit} vcffilterjdk \\
		--nocode  \\
		-f TMP/jeter.code \\
		TMP/jeter1.vcf > TMP/jeter2.vcf
	countIt "singleton" TMP/jeter1.vcf TMP/jeter2.vcf
	mv TMP/jeter2.vcf TMP/jeter1.vcf


	### mapability_bigwig #####################################################################################


	if ${mapability_bigwig?true:false} ; then

		# DukeMapability
		${jvarkit} vcfbigwig -tag mapability \
			-B "${mapability_bigwig}" TMP/jeter1.vcf > TMP/jeter2.vcf
		mv TMP/jeter2.vcf TMP/jeter1.vcf

		${jvarkit} vcffilterjdk --nocode   \\
				-e 'final String tag= "mapability"; return !variant.hasAttribute(tag) ||  (variant.getAttributeAsDouble(tag,0.0)==1.0);' TMP/jeter1.vcf > TMP/jeter2.vcf
		countIt "mapability" TMP/jeter1.vcf TMP/jeter2.vcf
		mv TMP/jeter2.vcf TMP/jeter1.vcf

	fi


	### phyloPBigWig #####################################################################################


	if ${with_phyloPBigWig && (phyloPBigWig?true:false)}
	then

		# PHYLOP
		${jvarkit} vcfbigwig -tag PHYLOP -B "${phyloPBigWig}" TMP/jeter1.vcf > TMP/jeter2.vcf
		mv TMP/jeter2.vcf TMP/jeter1.vcf

		if ${phyloP_treshold >= 0}
		then
			${jvarkit} vcffilterjdk --nocode   \\
					-e 'final String tag= "PHYLOP"; return !variant.hasAttribute(tag) ||  (variant.getAttributeAsDouble(tag,0.0)> ${phyloP_treshold} ;' TMP/jeter1.vcf > TMP/jeter2.vcf
			countIt "PHYLOP" TMP/jeter1.vcf TMP/jeter2.vcf
			mv TMP/jeter2.vcf TMP/jeter1.vcf
		fi
	fi


	### GNOMAD GENOME #####################################################################################

	if ${gnomad?true:false} ; then

		test -f "${gnomad}"

        	# gnomad genome
        	${jvarkit} vcfgnomad \\
			${args_vcfgnomad} \\
			--bufferSize 1000 \\
			-F '${gnomadPop}' \\
                	-g "${gnomad}" \\
			--max-af "${gnomadAF}" TMP/jeter1.vcf   > TMP/jeter2.vcf
		mv TMP/jeter2.vcf TMP/jeter1.vcf

		if ${with_gnomad_filtered_out} ; then

			bcftools view --header-only TMP/jeter1.vcf |\\
				grep "^##FILTER" |\\
				tr "<," "\\n" |\\
				grep '^ID=GNOMAD_' |\\
				awk -F '=' '{printf("%s FILTER ~ \\"%s\\" ",(NR==1?"":" ||"),\$2);}' | tr '"' "'"  > TMP/gnomad.filters

			bcftools view -e "`cat TMP/gnomad.filters`"  -O v -o TMP/jeter2.vcf TMP/jeter1.vcf
			countIt "gnomadgenome.${gnomadPop}" TMP/jeter1.vcf TMP/jeter2.vcf

			mv TMP/jeter2.vcf TMP/jeter1.vcf
		fi	

	fi


 	## FUNCTIONNAL ANNOTATION ##############################################################################



	    if  ${snpEffDir?true:false} ; then 

	   	 # snpeff
		 snpEff ${jvm}  eff -dataDir "\${PWD}/${snpEffDir}" \\
			-nodownload -noNextProt -noMotif -noInteraction -noLog -noStats -chr chr -i vcf -o vcf `cat ${snpeff_dbname}`  TMP/jeter1.vcf > TMP/jeter2.vcf
	         mv TMP/jeter2.vcf TMP/jeter1.vcf

	    fi

	    if ${!soacn.isEmpty()} ; then
	    
	    	# filter prediction
		${jvarkit} vcffilterso \
			${inverse_so?"--invert":""} \
			--remove-attribute  --rmnoatt \
			--acn "${soacn}" \
		   	TMP/jeter1.vcf  > TMP/jeter2.vcf

		countIt "prediction" TMP/jeter1.vcf TMP/jeter2.vcf
	        mv TMP/jeter2.vcf TMP/jeter1.vcf

	    fi


	    if ${!exclude_soacn.isEmpty()} ; then
	    
	    	# filter prediction
			${jvarkit} vcffilterso \
			--remove-attribute  --rmnoatt \
			--invert \
			--acn "${exclude_soacn}" \
		   	TMP/jeter1.vcf   2> /dev/null > TMP/jeter2.vcf

		countIt "exclude.prediction" TMP/jeter1.vcf TMP/jeter2.vcf
	        mv TMP/jeter2.vcf TMP/jeter1.vcf

	    fi

    # ALPHAMISSENSE #############################################################################################
	if ${(alphamissense_tabix?true:false) && with_alphamissense}
	then
		bcftools annotate -a "${alphamissense_tabix}" \\
                -H '##INFO=<ID=AM_PATHOGENOCITY,Number=1,Type=Float,Description="alphamissense pathogenocity ${alphamissense_tabix}.">' \\
                -H '##INFO=<ID=AM_CLASS,Number=1,Type=String,Description="alphamissense class ${alphamissense_tabix}.">' \\
                -c "CHROM,POS,REF,ALT,-,-,-,-,AM_PATHOGENOCITY,AM_CLASS" \\
                 --merge-logic "AM_PATHOGENOCITY:max,AM_CLASS:unique" \\
                -O v -o  TMP/jeter2.vcf TMP/jeter1.vcf


		if ${alphamissense_treshold >= 0}
		then
			mv TMP/jeter2.vcf TMP/jeter1.vcf
			bcftools view -i 'INFO/AM_PATHOGENOCITY >= ${alphamissense_treshold}' -O v -o TMP/jeter2.vcf TMP/jeter1.vcf
		fi

		countIt "alphamissense" TMP/jeter1.vcf TMP/jeter2.vcf
		mv TMP/jeter2.vcf TMP/jeter1.vcf
	fi

    # CONTRAST #############################################################################################

	if ${with_contrast}  && test -s TMP/cases.txt && test -s TMP/controls.txt ; then
		bcftools +contrast \
			-0 "TMP/controls.txt" \
			-1 "TMP/cases.txt" \
			-a PASSOC,FASSOC,NASSOC,NOVELAL,NOVELGT -O v -o TMP/jeter2.vcf TMP/jeter1.vcf
		mv TMP/jeter2.vcf TMP/jeter1.vcf

	fi	

	if ${rename_contigs}
	then
		# rename chromosomes  ####################################################################################
		awk -F '\t' '{printf("%s\t%s\\n",\$1,\$1);}' '${fai}' | sed 's/\tchr/\t/' > TMP/rename.tsv
		bcftools annotate --rename-chrs TMP/rename.tsv --threads ${task.cpus} -O v -o TMP/jeter2.vcf TMP/jeter1.vcf
		mv TMP/jeter2.vcf TMP/jeter1.vcf
	fi

	## update VCF ID. Useful for plink stuff, AFTER rename contig if chromosome was renamed #########################################################
	if ${with_setid} ; then
		bcftools annotate --set-id ${id_format}  -O v -o TMP/jeter2.vcf TMP/jeter1.vcf
		mv TMP/jeter2.vcf TMP/jeter1.vcf
	fi


bcftools sort -T TMP/sort --max-mem "${task.memory.giga}G" -O b -o "${prefix}.contig.bcf" TMP/jeter1.vcf
bcftools index  "${prefix}.contig.bcf"

countIt "final" TMP/jeter1.vcf "${prefix}.contig.bcf"
gzip --best TMP/variant_list.txt

mv TMP/variant_list.txt.gz "${prefix}.variant_list.txt.gz"

#   
# there is NO variant in the final VCF. No need to keep it
#
if test \$(bcftools query -f "\\n" "${prefix}.contig.bcf" |wc -l) -eq 0
then
	rm -vf "${prefix}.contig.bcf" "${prefix}.contig.bcf.csi"
fi



cat << __EOF__ > versions.yml
${task.process}:
	snpeffdb : \$(cat ${snpeff_dbname})
	so-acn: ${soacn}
__EOF__
"""
stub:
"""
touch versions.yml
"""
}
