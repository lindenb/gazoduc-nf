include { parseBoolean              } from '../../modules/utils/functions.nf'
include { isBlank                   } from '../../modules/utils/functions.nf'
include { VEP_INSTALL_PLUGINS       } from '../../modules/vep/install.plugins'
include { COMPLEX_VEP               } from '../../modules/vep/complex'


workflow VEP {
    take:
        metadata
        fasta
        fai
        dict
	vep_directory
	gnomad
	loeuf
	spliceai_snv
	spliceai_indel
        vcf
    main:
        versions = channel.empty()
	def plugins=[];
	
    if(metadata.with_spliceai==null) {
        log.warn("undefined VEP: with_spliceai")
        }
     if(metadata.with_loeuf==null) {
        log.warn("undefined VEP: with_loeuf")
        }
      if(metadata.with_utr_annotator==null) {
        log.warn("undefined VEP: with_utr_annotator")
        }  

	if(parseBoolean(metadata.with_spliceai)) {
		plugins.add("SpliceAI");
		}
	if(parseBoolean(metadata.with_loeuf)) {
		plugins.add("LOEUF");
		}
	if(parseBoolean(metadata.with_utr_annotator)) {
		plugins.add("UTRAnnotator");
		}


	if(plugins.isEmpty()) {
		plugins_dir_ch = [[id:"noplugin"],[]]
		}
	else
		{
        VEP_INSTALL_PLUGINS([plugins:"${plugins.join(",")}"]);
        versions = versions.mix(VEP_INSTALL_PLUGINS.out.versions)
        plugins_dir_ch = VEP_INSTALL_PLUGINS.out.directory
		}

	if(metadata.with_utr_annotator==null || parseBoolean(metadata.with_utr_annotator)) {
        DOWNLOAD_UTR_ANNOTATOR(dict)
        versions = versions.mix(DOWNLOAD_UTR_ANNOTATOR.out.versions)
        utr_ch = DOWNLOAD_UTR_ANNOTATOR.out.output
        }
    else {
        utr_ch = [[id:"noutrannot"],[]]
        }

    COMPLEX_VEP(
        fasta,
        fai,
        vep_directory,
        plugins_dir_ch,
        utr_ch,
        gnomad,
        loeuf,
        spliceai_snv,
        spliceai_indel,
        vcf
        )
    versions = versions.mix(COMPLEX_VEP.out.versions)
emit:
    vcf=COMPLEX_VEP.out.vcf
    versions
}

process DOWNLOAD_UTR_ANNOTATOR {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
    tuple val(meta),path("_dict")
output:
    tuple val(meta),path("*.txt"),emit:output
    path("versions.yml"),emit:versions
script:
    def f1="undefined";
    if(meta.ucsc_name=="hg38") {
	f1 = "uORF_5UTR_GRCh38_PUBLIC.txt"
	}
    else if(meta.ucsc_name=="hg19") {
	f1 = "uORF_5UTR_GRCh37_PUBLIC.txt"
	}
    def url = "https://github.com/ImperialCardioGenetics/UTRannotator/raw/refs/heads/master/${f1}"
"""
curl -L -o "${f1}" "${url}"


cat << END_VERSIONS > versions.yml
"${task.process}":
    db: ${url}
END_VERSIONS
"""
}

process APPLY_VEP_DEPRECATED {
tag "${meta.id?:vcf.baseName}"
label "process_single"// single is killed
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
    tuple val(meta1 ),path(fasta)
    tuple val(meta2 ),path(fai)
    tuple val(metax ),path(vep_directory)
    tuple val(meta3 ),path(plugindir)
    tuple val(meta4 ),path(utrfile)
    tuple val(meta5 ),path(gnomad_vcf),path(gnomad_tbi)
    tuple val(meta6 ),path(loeuf),path(loeuf_tbi)
    tuple val(meta7 ),path(spliceai_snv),path(spliceai_snv_tbi)
    tuple val(meta8 ),path(spliceai_indel),path(spliceai_indel_tbi)
    tuple val(meta  ),path(vcf)
output:
    tuple val(meta),path("*.vcf.gz"),emit:vcf
    path("versions.yml"),emit:versions
script:
    def with_loeuf =((task.ext.with_loeuf?:true).toBoolean() && loeuf)
    def with_spliceai =((task.ext.with_spliceai?:true).toBoolean() && spliceai_snv && spliceai_indel)
    def with_utrannotator =((task.ext.with_utrannotator?:true).toBoolean())
    def with_gnomad =((task.ext.with_gnomad?:true).toBoolean()) && gnomad_vcf
    def assembly = task.ext.assembly?:"GRCh38"
    def species = task.ext.species?:"homo_sapiens"
    def merged =  task.ext.merged?:true
    //def vep_directory = task.ext.vep_directory?:"/LAB-DATA/GLiCID/projects/BiRD_resources/apps/vep"
    def prefix = task.ext.prefix?:"${meta.id}.vep"
    def cache_version = task.ext.cache_version?:"113"
    //def spliceai_snv= task.ext.spliceai_snv?:"/LAB-DATA/GLiCID/projects/BiRD_resources/species/human/SpliceAI/spliceai_scores.raw.snv.hg38.vcf.gz"
    //def spliceai_indel = task.ext.spliceai_index?:"/LAB-DATA/GLiCID/projects/BiRD_resources/species/human/SpliceAI/spliceai_scores.raw.indel.hg38.vcf.gz"
    //def loeuf = task.ext.loeuf?:"/LAB-DATA/GLiCID/projects/BiRD_resources/species/human/LOEUF/supplement/loeuf_dataset_grch38.tsv.gz"
    def gnomad_fields = task.ext.gnomad_fields?:"AF_afr,AF_ami,AF_amr,AF_asj,AF_eas,AF_fin,AF_nfe,AF_oth,AF_raw,AF_sas" //AC,AC_afr,AC_afr_female,AC_afr_male,AC_ami,AC_ami_female,AC_ami_male,AC_amr,AC_amr_female,AC_amr_male,AC_asj,AC_asj_female,AC_asj_male,AC_eas,AC_eas_female,AC_eas_male,AC_female,AC_fin,AC_fin_female,AC_fin_male,AC_male,AC_nfe,AC_nfe_female,AC_nfe_male,AC_oth,AC_oth_female,AC_oth_male,AC_raw,AC_sas,AC_sas_female,AC_sas_male,AF,AF_afr,AF_afr_female,AF_afr_male,AF_ami,AF_ami_female,AF_ami_male,AF_amr,AF_amr_female,AF_amr_male,AF_asj,AF_asj_female,AF_asj_male,AF_eas,AF_eas_female,AF_eas_male,AF_female,AF_fin,AF_fin_female,AF_fin_male,AF_male,AF_nfe,AF_nfe_female,AF_nfe_male,AF_oth,AF_oth_female,AF_oth_male,AF_raw,AF_sas,AF_sas_female,AF_sas_male,nhomalt,nhomalt_afr,nhomalt_afr_female,nhomalt_afr_male,nhomalt_ami,nhomalt_ami_female,nhomalt_ami_male,nhomalt_amr,nhomalt_amr_female,nhomalt_amr_male,nhomalt_asj,nhomalt_asj_female,nhomalt_asj_male,nhomalt_eas,nhomalt_eas_female,nhomalt_eas_male,nhomalt_female,nhomalt_fin,nhomalt_fin_female,nhomalt_fin_male,nhomalt_male,nhomalt_nfe,nhomalt_nfe_female,nhomalt_nfe_male,nhomalt_oth,nhomalt_oth_female,nhomalt_oth_male,nhomalt_raw,nhomalt_sas,nhomalt_sas_female,nhomalt_sas_male
    def gnomad_max_af = task.ext.gnomad_max_af?:1.0
    def gnomad_max_af_filter = task.ext.gnomad_max_af_filter?:""
"""
mkdir -p TMP

bcftools query -l '${vcf}' |\\
    awk 'END{N=NR;if(N==0) N=1;B=5000.0/N;if(B<1000.0) B=1000;printf("%d\\n",int(B));}' > TMP/jeter.buffer_size


bcftools view "${vcf}" |\\
vep \\
    ${task.cpus>1?"--fork ${task.cpus}":""} \\
    --buffer_size `cat TMP/jeter.buffer_size` \\
    --cache \\
    --dir "${vep_directory}/" \\
    --species ${species} \\
    ${merged?"--merged":""} \\
    --assembly ${assembly} \\
    --cache_version "${cache_version}" \\
    --fasta "${params.fasta}" \\
    --dir_plugins "${plugindir}/" \\
    --offline \\
    --symbol \\
    --format vcf \\
    --force_overwrite \\
    --sift=b \\
    --polyphen=b \\
    ${with_gnomad?"--custom ${gnomad_vcf},gnomADg,vcf,exact,0,${gnomad_fields}":""} \\
    -o TMP/jeter.vcf \\
    --quiet \\
    --vcf \\
    --no_stats \\
    ${with_spliceai?"--plugin SpliceAI,snv=${spliceai_snv},indel=${spliceai_indel}":""} \\
    ${with_loeuf?"--plugin LOEUF,file=${loeuf},match_by=gene":""} \\
    ${with_utrannotator?"--plugin UTRAnnotator,file=${utrfile}":""}


if  ${with_gnomad}
then

cat << EOF > TMP/jeter.code
final String fields ="${gnomad_fields}";

final double max_freq = Arrays.stream(fields.split("[ ,;]")).
    filter(S->S.startsWith("gnomADg_AF_") && !S.contains("male")).
    flatMapToDouble(POP->getVepPredictionParser().
        getPredictions(variant).
        stream().
        map(P->P.hasAttribute(POP)?P.get(POP):"0").
        filter(S->!S.isEmpty()).
        mapToDouble(F->{
                try {
                    return Double.parseDouble(F);
                    }
                catch(final Throwable err)
                    {
                    System.err.println("Cannot parse Double ("+F+")");
                    return 0.0;
                    }
                })
    ).max().orElse(0.0);

if(max_freq > ${gnomad_max_af}) {
    return false;
    }

return  new VariantContextBuilder(variant).
    attribute("VEP_GNOMAD_MAX_AF",max_freq).
    make();

EOF

    awk '/^#CHROM/ {printf("##INFO=<ID=VEP_GNOMAD_MAX_AF,Number=A,Type=Float,Description=\\"Max frequencies in VEP gnomad fields.\\">\\n");} {print}' TMP/jeter.vcf |\\
        jvarkit -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP vcffilterjdk \\
            ${gnomad_max_af_filter.isEmpty()?"":"--filter \"${gnomad_max_af_filter}\""} \\
           -f  TMP/jeter.code > TMP/jeter2.vcf
    
    mv TMP/jeter2.vcf TMP/jeter.vcf

fi

bcftools view --threads ${task.cpus} -O z -o "${prefix}.vcf.gz" TMP/jeter.vcf

cat << END_VERSIONS > versions.yml
"${task.process}":
    db: todo
END_VERSIONS
"""
}
