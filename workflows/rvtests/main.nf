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
/** https://github.com/FINNGEN/regenie-pipelines */
// https://gitlab.univ-nantes.fr/pierre.lindenbaum/gazoduc-nf/-/blob/d9f89be7c2cccc39336ea282bd54e26146ca645e/workflows/regenie/main.nf

include { validateParameters                       } from 'plugin/nf-schema'
include { paramsHelp                               } from 'plugin/nf-schema'
include { paramsSummaryLog                         } from 'plugin/nf-schema'
include { samplesheetToList                        } from 'plugin/nf-schema'
include { BCFTOOLS_CONCAT_CONTIGS                  } from '../../subworkflows/bcftools/concat.contigs'
include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { jvarkitJar                               } from '../../modules/utils/functions.nf'
include { makeKey                                  } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { flatMapByIndex                           } from '../../modules/utils/functions.nf'
include { PLINK_BFILE2VCF                          } from '../../modules/plink/bfile2vcf'
include { REGENIE_STEP2                            } from '../../modules/regenie/step2'
include { PREPARE_USER_BED                         } from '../../subworkflows/bedtools/prepare.user.bed'
include { VCF_INPUT                                } from '../../subworkflows/nf/vcf_input'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref'
include { VCF_TO_CONTIGS                           } from '../../subworkflows/bcftools/vcf2contigs'
include { QQMAN                                    } from '../../modules/qqman/main.nf'
include { ZIP                                      } from '../../modules/utils/zip'
include { MULTIQC                                  } from '../../modules/multiqc'
include { COMPILE_VERSIONS                         } from '../../modules/versions'
include { JVARKIT_VCFSTATS                         } from '../../modules/jvarkit/vcfstats'
include { CIRCULAR_MANHATTAN                       } from '../../subworkflows/circular/manhattan'
include { BATIK                                    } from '../../subworkflows/batik'
include { READ_SAMPLESHEET                         } from '../../subworkflows/nf/read_samplesheet'
include { META_TO_PED                              } from '../../subworkflows/pedigree/meta2ped'

String extractAssoc(String fname) {
	def i= fname.lastIndexOf(".");
	fname=fname.substring(0,i);
	i= fname.lastIndexOf(".");
	return fname.substring(i+1);
	}



workflow {
	versions = channel.empty()
	multiqc = channel.empty()
	metadata = [id:"rvtests"]

	if(params.vcf==null) {
		log.warn("--vcf missing")
		exit -1
		}
	if(params.fasta==null) {
		log.warn("--fasta missing")
		exit -1
		}

	if(params.samplesheet==null) {
		log.warn("--samplesheet missing")
		exit -1
		}

  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
	PREPARE_ONE_REFERENCE(
			metadata.plus(with_scatter:false),
			channel.of(params.fasta).map{f->file(f)}.map{f->[[id:f.baseName],f]}
			)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)


   /***************************************************
   *
   * PREPARE BED
   *
   */
  if(params.bed==null) {
		bed =  PREPARE_ONE_REFERENCE.out.scatter_bed
		}
	else 
		{
		PREPARE_USER_BED(
				metadata.plus([:]),
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				PREPARE_ONE_REFERENCE.out.dict,
				PREPARE_ONE_REFERENCE.out.scatter_bed,
				channel.of([[id:"capture"],file(params.bed)])
				)
		versions = versions.mix(PREPARE_USER_BED.out.versions)
		multiqc = multiqc.mix(PREPARE_USER_BED.out.multiqc)
		bed = PREPARE_USER_BED.out.bed
		}

   /***************************************************
   *
   * VCF_INPUT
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
	
   /***************************************************
    *
    * VCF_INPUT
    *
    */
	READ_SAMPLESHEET(
		metadata.plus([arg_name:"samplesheet"]),
		params.samplesheet
		)
	versions = versions.mix(READ_SAMPLESHEET.out.versions)

    META_TO_PED(
		metadata,
		VCF_INPUT.out.vcf.map{meta,vcf,_tbi->[meta,vcf]}.toSortedList().map{array->array[0]},
		READ_SAMPLESHEET.out.samplesheet
		)
    versions = versions.mix(META_TO_PED.out.versions)



	/** extract contig for each vcf */
	VCF_TO_CONTIGS(metadata, VCF_INPUT.out.vcf)
	versions = versions.mix(VCF_TO_CONTIGS.out.versions)

	/* check the only one vcf, or one contig/vcf */
	VCF_TO_CONTIGS.out.vcf
		.map{meta,vcf,_tbi->[meta.contig,vcf]}
		.groupTuple()
		.filter{contig,array->array.size()!=1}
		.map{contig,array->"ERROR  : multiple vcf for contig ${contig} e.g: ${array[0]} and ${array[1]}."}
		.mix(VCF_INPUT.out.vcf
			.count()
			.map{c->(c==1L?"":"More than one vcf")}
			.filter{s->!isBlank(s)}
			)
			.collect()
			.filter{array->array.size() > 1} /* two error flags */
			.subscribe{array->throw new IllegalArgumentException("${array.join(" ")}")}

	
	/*run statistics over the vcf */
	JVARKIT_VCFSTATS(
		META_TO_PED.out.sample2status,
		VCF_INPUT.out.vcf
			.map{meta,vcf,tbi->[[id:"input_vcf"],vcf,tbi]}
			.groupTuple()
			.map{meta,vcf,tbi->[meta,vcf.sort(),tbi.sort()]}
		)
	versions = versions.mix(JVARKIT_VCFSTATS.out.versions)
	multiqc = multiqc.mix(JVARKIT_VCFSTATS.out.json)

	/**
	 *
	 * NORMALIZE_VCF
	 *
	 */
	NORMALIZE_VCF(
		META_TO_PED.out.all_samples.first(),
		VCF_TO_CONTIGS.out.vcf
		)
	versions = versions.mix(NORMALIZE_VCF.out.versions)
	vcf_ch = NORMALIZE_VCF.out.vcf
		.map{meta,vcf,tbi->[meta.plus(id:makeKey([vcf,meta.contig])),vcf,tbi]} // git a unique id vcf/contig to vcf stream
	
	rvtests_samplesheet_ch = channel.empty()

	/**
	 * ANNOTATIONS
	 */
	if(parseBoolean(params.with_functional_annotations)) {
		SETFILE_FOR_FUNCTIONAL_ANNOT(vcf_ch)
		versions = versions.mix(SETFILE_FOR_FUNCTIONAL_ANNOT.out.versions)
		
		rvtests_samplesheet_ch = rvtests_samplesheet_ch.mix(
			SETFILE_FOR_FUNCTIONAL_ANNOT.out.samplesheet
				.flatMap{row->flatMapByIndex(row,1)}
				.map{meta,sheet->[meta.plus(id:makeKey(sheet),type:"functional"),sheet]}
			)
		}

	/**
	 *
	 * Sliding windows for Regenie
	 * A pair of integers window_size,window_shift
	 *
	 */ 
	if(!isBlank(params.sliding_windows) && "A"=="B") {
		windows_ch = channel.of("${params.sliding_windows}").
			flatMap{T->{
			def L=[];
			def a = T.split("[,]");
			if(a.size()%2!=0) throw new IllegalArgumentException("not a pair ${params.sliding}");
			for(int i=0;i<a.size();i+=2) {
				L.add([ (a[i+0] as int) , (a[i+1] as int) ]);
				}
			return L;
			}}

		SETFILE_FOR_SLIDING_WINDOWS(
			vcf_ch
				.combine(windows_ch)
				.map{meta,vcf,tbi,w_size,w_shift->[meta.plus(win_size:w_size,win_shift:w_shift,id:meta.id+"_"+meta.contig),vcf,tbi]}
			)
		versions = versions.mix(SETFILE_FOR_SLIDING_WINDOWS.out.versions)

		}


	APPLY_RVTEST(
		META_TO_PED.out.rvtests_ped.first(),
		rvtests_samplesheet_ch
		)
	versions = versions.mix(APPLY_RVTEST.out.versions)


	GROUP_BY_TEST(
		APPLY_RVTEST.out.assoc
			.flatMap{row->flatMapByIndex(row,1)}
			.map{meta,assoc->[[id:extractAssoc(assoc.name)+".${meta.type}",type:meta.type],assoc]}
			.groupTuple()
			.map{meta,files->[meta.plus(assoc:meta.id),files.sort()]}
		)
	versions = versions.mix(GROUP_BY_TEST.out.versions)
	multiqc = multiqc.mix(GROUP_BY_TEST.out.multiqc)


	QQMAN(GROUP_BY_TEST.out.qqman)
	versions = versions.mix(QQMAN.out.versions)
	multiqc = multiqc.mix(QQMAN.out.manhattan)
	multiqc = multiqc.mix(QQMAN.out.qqplot)

	if(1==2) {
	
	
	

	/**
	 * Make circos plots
	 */
	if(parseBoolean(params.with_circos)) {
		to_manhattan = to_qqman
			.map{meta,f->[meta,f,f]}/* duplicate regenie file */
			.splitCsv(header:true,sep:' '/*space */)
			.filter{_meta,row,_f->row.LOG10P!=null && row.LOG10P!="NA" && (row.LOG10P as double)>= (params.circos_treshold as double)} /* keep files having good p_value */
			.map{meta,_row,f->[meta,f]}
			.unique()


		CIRCULAR_MANHATTAN(
			metadata,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			GTF_INPUT.out.gtf.map{meta,gtf,_tbi->[meta,gtf]},
			to_manhattan
			)
			
		versions = versions.mix(CIRCULAR_MANHATTAN.out.versions)
		multiqc = multiqc.mix(CIRCULAR_MANHATTAN.out.multiqc)

		BATIK(
			metadata.plus(
				with_pdf:true,
				with_png:true,
				with_jpg:false
				),
			CIRCULAR_MANHATTAN.out.svg
			)
		versions = versions.mix(BATIK.out.versions)
		multiqc = multiqc.mix(BATIK.out.multiqc)
		}
	}

	COMPILE_VERSIONS(versions.collect().map{it.sort()})

	MULTIQC(
		[[id:"noconfig"],[]],
		multiqc.map{meta,f->f}
			.mix(COMPILE_VERSIONS.out.multiqc)
			.collect()
			.map{files->[[id:"rvtests"],files.sort()]}
		)

	ZIP(
		QQMAN.out.manhattan
			.mix(QQMAN.out.qqplot)
			.mix(GROUP_BY_TEST.out.assoc)
			.map{_meta,f->f}
			.collect()
			.map{files->[[id:"rvtests"],files.sort()]}
		)
	versions = versions.mix(ZIP.out.versions)
	}

runOnComplete(workflow)



/**
 * normalize vcf for rvtests, changing chromosome notation 'chr1' to '1'
 */
process NORMALIZE_VCF {
label "process_single"
tag "${meta.id} ${meta.contig}"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta1), path(all_samples)
	tuple val(meta), path(vcf),path(tbi)
output:
	tuple val(meta),path("*.vcf.gz"),path("*.vcf.gz.tbi"),emit:vcf
	path("versions.yml"),emit:versions
script:
	def contig = meta.contig
	def prefix  = task.ext.prefix?:"${meta.id}.${contig}"
"""
mkdir -p TMP
echo "${contig}\t${contig}" | sed 's/\tchr/\t/' > TMP/contigs.txt

bcftools view \\
	--regions "${contig}"  \\
	--threads ${task.cpus} \\
	--samples-file "${all_samples}" \\
	-O u \\
	"${vcf}" |\\
	bcftools annotate \\
		-i 'AC[*]>0' \\
		${contig.startsWith("chr")?"--rename-chrs TMP/contigs.txt":""} \\
		-x 'FILTER,ID,QUAL,^FORMAT/GT' \\
		-O z \\
		-o TMP/jeter.vcf.gz

bcftools index --threads ${task.cpus} -f -t  TMP/jeter.vcf.gz

mv TMP/jeter.vcf.gz ${prefix}.vcf.gz
mv TMP/jeter.vcf.gz.tbi ${prefix}.vcf.gz.tbi

cat << END_VERSIONS > versions.yml
"${task.process}":
        bcftools: "\$(bcftools version | awk '(NR==1) {print \$NF;}')"
END_VERSIONS
"""
stub:
	def prefix  = task.ext.prefix?:"${meta.id}.${contig}"
"""
touch versions.yml ${prefix}.norm.vcf.gz ${prefix}.norm.vcf.gz.tbi
"""
}

process SETFILE_FOR_FUNCTIONAL_ANNOT {
label "process_single"
tag "${meta.id} ${meta.contig}"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta),path(vcf),path(tbi)
output:
	tuple val(meta),path("*.tsv",arity:'0..*'),emit:samplesheet
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}.func"
	def args1 = task.ext.args1?:""
	def jvm = "-XX:-UsePerfData -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP"
	def jvarkit = task.ext.jvarkit?:"java ${jvm} -jar ${jvarkitJar()}"
	def soacn = task.ext.soacn?:"SO:0001818,SO:0001629"
	def extractors = task.ext.extractors?:"ANN/GeneId,ANN/FeatureId"
	def lines = task.ext.lines?:1000
"""
mkdir -p TMP/OUT1
set -x

bcftools view ${args1} ${vcf} |\\
	${jvarkit} vcffilterso --acn '${soacn}' -r -R |\\
	${jvarkit} vcfgenesplitter --extractors '${extractors}' -o TMP/OUT1

find TMP/OUT1 -type f -name "*.vcf.gz" | while read F
do
	bcftools index -f -t "\${F}"
	basename "\${F}" .vcf.gz | tr "\\n" "\t" > TMP/jeter.setFile

	bcftools query -f '%CHROM\t%POS0\t%END' "\${F}" |\\
		sort -T TMP -t '\t' -k1,1V -k2,2n |\\
		bedtools merge |\\
		awk -F '\t' '{printf("%s:%s-%s\\n",\$1,int(\$2)+1,\$3);}' |\\
		paste -s -d',' >> TMP/jeter.setFile
	
	mv "TMP/jeter.setFile" "\${F}.setFile"
done

mv TMP/OUT1 ./

find \${PWD}/OUT1 -type f -name "*.vcf.gz" | sort -T TMP | while read F
do
	basename "\${F}" .vcf.gz | tr "\\n" "\t" >> TMP/jeter.tsv
	echo "\${F}"  | tr "\\n" "\t" >> TMP/jeter.tsv
	echo "\${F}.tbi"  | tr "\\n" "\t" >> TMP/jeter.tsv
	echo "\${F}.setFile"  >> TMP/jeter.tsv
done

split -a 9  --additional-suffix=.samplesheet.tsv --lines=${lines} TMP/jeter.tsv "${prefix}."


cat << EOF > versions.yml
"${task.process}":
	java : \$(java --version |head)
	soacn : ${soacn}
	extractors : ${extractors}
EOF
"""
stub:
def prefix = task.ext.prefix?:"${meta.id}.func"
"""
touch versions.yml "${prefix}.tsv"
"""
}



process APPLY_RVTEST {
tag "${meta.id}"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/rvtests.yml"
input:
    tuple val(meta1), path(pedigree)
    tuple val(meta ), path(samplesheet)
output:
    tuple val(meta),path("*.assoc", arity: '0..*'),emit:assoc
    path("versions.yml"),emit:versions
script:
    def args1 = task.ext.args1?: "--burden cmc,zeggini,mb,fp,exactCMC,cmcWald,rarecover,cmat --vt price,analytic --kernel 'skat[nPerm=1000],kbac,skato'"
    def prefix= task.ext.prefix?:"${meta.id}.rvtests"
    def pheno_name = task.ext.pheno_name?:"y1"
"""

mkdir -p TMP/OUT
cat ${samplesheet} | while read ID VCF TBI SETFILE
do

rvtest \\
    --noweb \\
    --numThread "${task.cpus}" \\
    --inVcf "\${VCF}" \\
    --setFile "\${SETFILE}" \\
    --pheno "${pedigree}" \\
    --out "TMP/OUT/\${ID}.out" \\
    --pheno-name ${pheno_name} \\
	${args1} 2>> ${prefix}.rvtests.stderr

done

find TMP/OUT/ -type f -name "*.assoc" | grep -o '\\.[0-9a-zA-Z]*\\.assoc\$' | cut -d '.' -f 2 | sort | uniq | while read EXT
do
	rm -f TMP/jeter.header TMP/jeter.body
	find TMP/OUT/ -type f -name "*.\${EXT}.assoc" | while read F
	do
		awk '(NR==1)' "\${F}" > TMP/jeter.header
		awk '(NR>1)' "\${F}" >> TMP/jeter.body
	done

	cat TMP/jeter.header TMP/jeter.body > "${prefix}.\${EXT}.assoc"
done


cat << EOF > versions.yml
${task.process}:
    rvtests:  \$(grep "Program version" "${prefix}.rvtests.stderr"  | cut -d ':' -f 2-)
EOF
"""
stub:
    def prefix= task.ext.prefix?:"${meta.id}.rvtests"
"""
touch versions.yml "${prefix}.assoc"
"""
}


process GROUP_BY_TEST {
tag "${meta.id}"
afterScript "rm -f jeter.tsv"
input:
	tuple val(meta),path(assocs)
output:
	tuple val(meta),path("*.assoc.tsv.gz"),emit:assoc
	tuple val(meta),path("*_mqc.tsv"),emit:multiqc
	tuple val(meta),path("*.qqman.tsv.gz"),emit:qqman
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}"
	def n_best_lines = task.ext.n_best_lines?:10
"""
hostname 1>&2
mkdir -p TMP

cat << EOF > TMP/jeter.list
${assocs.join("\n")}
EOF

head -n 1 '${assocs[0]}' > TMP/jeter.tsv


KEY=`head -n1 '${assocs[0]}' | awk -F '\t' 'BEGIN{K=""} (NR==1) {for(j=1;j<=3 && K=="";j++) {for(i=1;i<=NF && K=="";i++) {if((\$i=="Pvalue" && j==1) || (\$i=="PermPvalue" && j==2) || (\$i=="PvalueTwoSide" && j==3)){K=i;break;}}}} END {print K}' `
echo "KEY=\${KEY}" 1>&2

xargs -a TMP/jeter.list cat | \\
    grep -v -E  '^(Gene|CHROM|Range)\t' |\\
    LC_ALL=C sort -S ${task.memory.kilo} -t '\t' -T TMP -k\${KEY},\${KEY}g | uniq >> TMP/jeter.tsv


awk -F '\t' -vk=\${KEY} '(\$k !="NA" && \$k!="nan" && \$k!="-nan")' TMP/jeter.tsv  |\\
	awk 'BEGIN {N=0;} {if(N+1 > ${n_best_lines}) next; N++; print;}'  > ${prefix}_best_mqc.tsv



awk -F '\t' -vKEY=\${KEY} 'BEGIN {
		K=int(KEY);
		R=-1;
		FS="\t";
		OFS="\t";
		}
	(NR==1) {
		for(i=1;i<=NF && R<0;i++) {
			if(\$i=="RANGE") {R=i;}
			} 
		printf("SNP\tCHR\tBP\tP\\n");
		next;
		}
		{
		if(K<0 || R<0 || \$K=="NA" || \$K=="-nan" || \$K=="nan") next;
		split(\$R,a,/[:-]/);
		C=a[1];
		gsub("^chr","",C);
		if(C=="X") {C="23";}
		else if(C=="Y") {C="24";} 
		if(int(C)<0) next;
		printf("%s\t%s\t%s\t%s\\n",\$1,C,a[2],\$K);}' TMP/jeter.tsv | gzip --best > TMP/jeter.qqman.gz


gzip --best TMP/jeter.tsv 

mv TMP/jeter.tsv.gz "${prefix}.assoc.tsv.gz"
mv TMP/jeter.qqman.gz "${prefix}.qqman.tsv.gz"

cat << EOF > versions.yml
${task.process}:
	awk: todo
EOF

"""
stub:
	def prefix = task.ext.prefix?:"${meta.id}"
"""
touch versions.yml "${prefix}.tsv"
"""
}




process SETFILE_FOR_SLIDING_WINDOWS {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
	tuple val(meta),path(vcf),path(tbi)
output:
	tuple val(meta),path("*.setFile"),optional:true,emit:setFile
	path("versions.yml"),emit:versions
script:
	def contig = meta.contig
	def args1 = task.ext.args1?:""
	def win_size = meta.win_size
	def win_shift = meta.win_shift
	def prefix = task.ext.prefix?:"${meta.id}.sliding.w${win_size}_s${win_shift}"
"""
mkdir -p TMP/OUT1


# create sliding bed
bcftools index -s "${vcf}" |\\
	awk -F '\t' '{printf("%s\t0\t%s\\n",\$1,\$2);}' |\\
	bedtools makewindows -w ${win_size} -s ${win_shift} -i - |\\
	awk -F '\t' '{printf("%s:%d-%s\\n",\$1,int(\$2)+1,\$3);}' | while read RGN
	do
		bcftools query --regions "\${RGN}" ${args1} -f '%CHROM:%POS-%END'  ${vcf} |\\
			uniq |\\
			paste -s -d','|\\
			awk -v RGN="\${RGN}" 'BEGIN {R2=RGN;gsub(/[^A-Za-z0-9]+/,"_",R2);} {printf("%s.sliding.w${win_size}_s${win_shift}\t%s\\n",R2,\$0);}' >> TMP/jeter.setFile
	done

mv TMP/jeter.setFile ${prefix}.setFile || true

touch versions.yml
"""
stub:
"""
touch versions.yml 
"""
}


process SETFILE_FOR_BED {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
input:
	tuple val(meta1),path(bed)
	tuple val(meta),path("VCF/*")
output:
	tuple val(meta),path("*.setFile"),optional:true,emit:setFile
	path("versions.yml"),emit:versions
script:
	def contig = meta.contig
	def args1 = task.ext.args1?:""
	def win_size = meta.win_size
	def win_shift = meta.win_shift
	def prefix = task.ext.prefix?:"${meta.id}.bed${meta1.id}"
"""
mkdir -p TMP/OUT1

find VCF -name "*.vcf.gz" > TMP/jeter.list



${bed.name.endsWith(".gz")?"gunzip -c":"cat"} "${bed}" |\\
	sed 's/^chr//' |\\
	awk -F '\t' '{S=\$4;if(NF<4 || S=="") {S=sprintf("%s_%s_%s",\$1,\$2,\$3);} printf("%s\t%s\t%s\\n",\$1,\$2,\$3,S);}' |\\
	sort -T TMP -t '\t' -k1,1 -k2,2n |\\
	uniq > TMP/jeter1.bed

cut -f1,2,3  TMP/jeter1.bed |\\
	sort -T TMP -t '\t' -k1,1 -k2,2n |\\
	bedtools merge > TMP/jeter2.bed

bcftools concat --drop-genotypes ${args1} --file-list TMP/jeter.list --regions-file TMP/jeter2.bed  -O u |\\
	bcftools query --regions-file TMP/jeter.bed -f '%CHROM\t%POS0\t%END' |\\
	sort -T TMP -t '\t' -k1,1 -k2,2n |\\
	uniq > TMP/jeter3.bed

bedtools intersect -a TMP/jeter1.bed -b TMP/jeter2.bed -wa -wb |\\
	awk -F '\t' '{printf("%s\t%s:%s-%s\\n",\$4,\$1,int(\$2),\$3);}' |
	datamash groupby 1 unique 2 | while read RGNID RGN
	do
		echo "\${RGN}" | tr ":-" "\t" > TMP/jeter.bed
		bcf
		
			uniq |\\
			paste -s -d','|\\
			awk -v RGN="\${RGNID}" 'BEGIN {R2=RGNID;gsub(/[^A-Za-z0-9]+/,"_",R2);} {printf("\t%s\\n",R2,\$0);}' >> TMP/jeter.setFile
	done

mv TMP/jeter.setFile ${prefix}.setFile || true

touch versions.yml
"""
stub:
"""
touch versions.yml 
"""
}
