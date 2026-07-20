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
include {isBlank } from '../../../modules/utils/functions.nf'
include {verify  } from '../../../modules/utils/functions.nf'


process SIMPLE_VEP {
tag "${meta.id?:vcf.baseName}"
label "process_single"// single is killed
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
    tuple val(meta1 ),path(fasta)
    tuple val(meta2 ),path(fai)
    tuple val(metax ),path(vep_directory)
    tuple val(meta  ),path(vcf)
output:
    tuple val(meta),path("*.vcf.gz"),emit:vcf
    path("versions.yml"),emit:versions
script:
    def ucsc_name= meta1.ucsc_name
    verify(!isBlank(ucsc_name),"ucsc_name is blank")
    
    def assembly = task.ext.assembly?:"";
    //def accessions  = task.ext.accessions?:""

    if(isBlank(assembly)) {
     if(ucsc_name=="hg19") {
        assembly = "GRCh37"
        }
     else if(ucsc_name=="hg38") {
        assembly = "GRCh38"
        }
     }
    verify(!isBlank(assembly),"assembly is blank")
    
    def species = task.ext.species?:""
    if(isBlank(species) && (ucsc_name=="hg19" || ucsc_name=="hg38")) {
        species = "homo_sapiens"
        }
    verify(!isBlank(species),"species is blank")
    def merged =  task.ext.merged?:true
    def prefix = task.ext.prefix?:"${meta.id}.vep"


    def cache_version = task.ext.cache_version?:""
    if(isBlank(cache_version)) {
     if(ucsc_name=="hg19") {
        cache_version = "104"
        }
     else if(ucsc_name=="hg38") {
        cache_version = "113"
        }
     }
    verify(!isBlank(cache_version),"cache_version is blank")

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
    --offline \\
    --symbol \\
    --format vcf \\
    --force_overwrite \\
    --sift=b \\
    --polyphen=b \\
    -o TMP/jeter.vcf \\
    --quiet \\
    --vcf \\
    --no_stats 

bcftools view -O z -o TMP/jeter.vcf.gz TMP/jeter.vcf
mv TMP/jeter.vcf.gz ${prefix}.vcf.gz

cat << END_VERSIONS > versions.yml
"${task.process}":
    db: todo
END_VERSIONS
"""
stub:
    def prefix = task.ext.prefix?:"${meta.id}.vep"
"""
touch versions.yml ${prefix}.vcf.gz
"""
}
