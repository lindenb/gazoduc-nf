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
include { parseBoolean } from  '../../utils/functions.nf'

process COMPLEX_VEP {
tag "${meta.id?:vcf.baseName}"
label "process_single"// single is killed
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
    tuple val(meta1 ),path(fasta)
    tuple val(meta2 ),path(fai)
    tuple val(meta3 ),path(vep_directory)
    tuple val(meta4 ),path(plugindir)
    tuple val(meta5 ),path(utrfile)
    tuple val(meta6 ),path(gnomad_vcf),path(gnomad_tbi)
    tuple val(meta7 ),path(loeuf),path(loeuf_tbi)
    tuple val(meta8 ),path(spliceai_snv),path(spliceai_snv_tbi)
    tuple val(meta9 ),path(spliceai_indel),path(spliceai_indel_tbi)
    tuple val(meta  ),path(vcf)
output:
    tuple val(meta),path("*.vcf.gz"),emit:vcf
    path("versions.yml"),emit:versions
script:
    def with_plugins = (plugindir?true:false)
    def with_loeuf = (parseBoolean(task.ext.with_loeuf?:true) && with_plugins && loeuf)
    def with_spliceai = parseBoolean(task.ext.with_spliceai?:true) && with_plugins && spliceai_snv && spliceai_indel
    def with_utrannotator = (with_plugins && parseBoolean((task.ext.with_utrannotator?:true)))
    def with_gnomad = parseBoolean(task.ext.with_gnomad?:true) && gnomad_vcf
    def assembly =  task.ext.assembly?:"undefined"
    if(meta2.ucsc_name=="hg38") {
        assembly = "GRCh38"
        }
    else if(meta2.ucsc_name=="hg19") {
        assembly = "GRCh37"
        }
    
    def species = task.ext.species?:"undefined";
    if(species=="undefined" && (meta2.ucsc_name=="hg19" || meta2.ucsc_name=="hg38")) {
        species = "homo_sapiens"
        }
    
    def merged =  parseBoolean(task.ext.merged?:true)
    def prefix = task.ext.prefix?:"${meta.id}.vep"
    def cache_version = task.ext.cache_version?:"undefined"
    if(cache_version=="undefined") {
        if(meta2.ucsc_name=="hg38") {
            cache_version = "113"
            }
        else if(meta2.ucsc_name=="hg19") {
            cache_version = "104"
            }
        }
    
    //def spliceai_snv= task.ext.spliceai_snv?:"/LAB-DATA/GLiCID/projects/BiRD_resources/species/human/SpliceAI/spliceai_scores.raw.snv.hg38.vcf.gz"
    //def spliceai_indel = task.ext.spliceai_index?:"/LAB-DATA/GLiCID/projects/BiRD_resources/species/human/SpliceAI/spliceai_scores.raw.indel.hg38.vcf.gz"
    //def loeuf = task.ext.loeuf?:"/LAB-DATA/GLiCID/projects/BiRD_resources/species/human/LOEUF/supplement/loeuf_dataset_grch38.tsv.gz"
    def gnomad_fields = task.ext.gnomad_fields?:"AF_afr,AF_ami,AF_amr,AF_asj,AF_eas,AF_fin,AF_nfe,AF_oth,AF_raw,AF_sas" //AC,AC_afr,AC_afr_female,AC_afr_male,AC_ami,AC_ami_female,AC_ami_male,AC_amr,AC_amr_female,AC_amr_male,AC_asj,AC_asj_female,AC_asj_male,AC_eas,AC_eas_female,AC_eas_male,AC_female,AC_fin,AC_fin_female,AC_fin_male,AC_male,AC_nfe,AC_nfe_female,AC_nfe_male,AC_oth,AC_oth_female,AC_oth_male,AC_raw,AC_sas,AC_sas_female,AC_sas_male,AF,AF_afr,AF_afr_female,AF_afr_male,AF_ami,AF_ami_female,AF_ami_male,AF_amr,AF_amr_female,AF_amr_male,AF_asj,AF_asj_female,AF_asj_male,AF_eas,AF_eas_female,AF_eas_male,AF_female,AF_fin,AF_fin_female,AF_fin_male,AF_male,AF_nfe,AF_nfe_female,AF_nfe_male,AF_oth,AF_oth_female,AF_oth_male,AF_raw,AF_sas,AF_sas_female,AF_sas_male,nhomalt,nhomalt_afr,nhomalt_afr_female,nhomalt_afr_male,nhomalt_ami,nhomalt_ami_female,nhomalt_ami_male,nhomalt_amr,nhomalt_amr_female,nhomalt_amr_male,nhomalt_asj,nhomalt_asj_female,nhomalt_asj_male,nhomalt_eas,nhomalt_eas_female,nhomalt_eas_male,nhomalt_female,nhomalt_fin,nhomalt_fin_female,nhomalt_fin_male,nhomalt_male,nhomalt_nfe,nhomalt_nfe_female,nhomalt_nfe_male,nhomalt_oth,nhomalt_oth_female,nhomalt_oth_male,nhomalt_raw,nhomalt_sas,nhomalt_sas_female,nhomalt_sas_male
    //def gnomad_max_af = task.ext.gnomad_max_af?:1.0
    //def gnomad_max_af_filter = task.ext.gnomad_max_af_filter?:""
    def args1 = task.ext.args1?:"--sift=b --polyphen=b "
    def with_sift = parseBoolean(task.ext.with_sift?:true)
    def with_polyphen = parseBoolean(task.ext.with_polyphen?:true)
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
    --fasta "${fasta}" \\
    ${plugindir?"--dir_plugins \"${plugindir}/\" ":""} \\
    --offline \\
    --symbol \\
    --format vcf \\
    --force_overwrite \\
    ${args1} \\
    ${with_sift?"--sift b ":""} \\
    ${with_polyphen?"":"--polyphen b"} \\
    ${with_gnomad?"--custom ${gnomad_vcf},gnomADg,vcf,exact,0,${gnomad_fields}":""} \\
    -o TMP/jeter.vcf \\
    --quiet \\
    --vcf \\
    --no_stats \\
    ${with_spliceai?"--plugin SpliceAI,snv=${spliceai_snv},indel=${spliceai_indel}":""} \\
    ${with_loeuf?"--plugin LOEUF,file=${loeuf},match_by=gene":""} \\
    ${with_utrannotator?"--plugin UTRAnnotator,file=${utrfile}":""}



bcftools view --threads ${task.cpus} -O z -o "${prefix}.vcf.gz" TMP/jeter.vcf

cat << END_VERSIONS > versions.yml
"${task.process}":
    vep: ${species} ${assembly} ${cache_version}  ${merged?"merged":""}
END_VERSIONS
"""
}


/***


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
**/
