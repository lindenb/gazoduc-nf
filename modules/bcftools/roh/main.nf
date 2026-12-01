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

/*

About:   HMM model for detecting runs of autozygosity.
Usage:   bcftools roh [options] <in.vcf.gz>

General Options:
        --AF-dflt <float>              if AF is not known, use this allele frequency [skip]
        --AF-tag <TAG>                 use TAG for allele frequency
        --AF-file <file>               read allele frequencies from file (CHR\tPOS\tREF,ALT\tAF)
    -b  --buffer-size <int[,int]>      buffer size and the number of overlapping sites, 0 for unlimited [0]
                                           If the first number is negative, it is interpreted as the maximum memory to
                                           use, in MB. The default overlap is set to roughly 1% of the buffer size.
    -e, --estimate-AF [TAG],<file>     estimate AF from FORMAT/TAG (GT or PL) of all samples ("-") or samples listed
                                            in <file>. If TAG is not given, the frequency is estimated from GT by default
        --exclude <expr>               exclude sites for which the expression is true
    -G, --GTs-only <float>             use GTs and ignore PLs, instead using <float> for PL of the two least likely genotypes.
                                           Safe value to use is 30 to account for GT errors.
        --include <expr>               select sites for which the expression is true
    -i, --ignore-homref                skip hom-ref genotypes (0/0)
        --include-noalt                include sites with no ALT allele (ignored by default)
    -I, --skip-indels                  skip indels as their genotypes are enriched for errors
    -m, --genetic-map <file>           genetic map in IMPUTE2 format, single file or mask, where string "{CHROM}"
                                           is replaced with chromosome name
    -M, --rec-rate <float>             constant recombination rate per bp
    -o, --output <file>                write output to a file [standard output]
    -O, --output-type [srz]            output s:per-site, r:regions, z:compressed [sr]
    -r, --regions <region>             restrict to comma-separated list of regions
    -R, --regions-file <file>          restrict to regions listed in a file
        --regions-overlap 0|1|2        Include if POS in the region (0), record overlaps (1), variant overlaps (2) [1]
    -s, --samples <list>               list of samples to analyze [all samples]
    -S, --samples-file <file>          file of samples to analyze [all samples]
    -t, --targets <region>             similar to -r but streams rather than index-jumps
    -T, --targets-file <file>          similar to -R but streams rather than index-jumps
        --targets-overlap 0|1|2        Include if POS in the region (0), record overlaps (1), variant overlaps (2) [0]
        --threads <int>                use multithreading with <int> worker threads [0]

HMM Options:
    -a, --hw-to-az <float>             P(AZ|HW) transition probability from HW (Hardy-Weinberg) to AZ (autozygous) state [6.7e-8]
    -H, --az-to-hw <float>             P(HW|AZ) transition probability from AZ to HW state [5e-9]
    -V, --viterbi-training <float>     estimate HMM parameters, <float> is the convergence threshold, e.g. 1e-10 (experimental)



output:

# This file was produced by: bcftools roh(1.25+htslib-1.25)
# The command line was: bcftools roh ...
#
# RG    [2]Sample       [3]Chromosome   [4]Start        [5]End  [6]Length (bp)  [7]Number of markers    [8]Quality (average fwd-bwd phred score)
RG      SAMPLE_NAME     chrX    10112   247831  237720  211     87.5
RG      SAMPLE_NAME     chrX    479323  485608  6286    43      59.9
RG      SAMPLE_NAME     chrX    918376  922425  4050    43      69.0
RG      SAMPLE_NAME     chrX    994978  1000617 5640    13      14.6
RG      SAMPLE_NAME     chrX    1066069 1077471 11403   32      73.2
RG      SAMPLE_NAME     chrX    1262889 1280546 17658   71      75.1
RG      SAMPLE_NAME     chrX    1467971 1505526 37556   78      83.9
RG      SAMPLE_NAME     chrX    1562198 1598128 35931   91      92.9
RG      SAMPLE_NAME     chrX    1923125 1938977 15853   32      72.6
RG      SAMPLE_NAME     chrX    2231967 2345878 113912  190     90.3
RG      SAMPLE_NAME     chrX    156006304       156029920       23617   63      99.0

*/

process BCFTOOLS_ROH {
    label "process_single"
    tag "${meta.id}"
    conda "${moduleDir}/../../../conda/bcftools.yml"
    afterScript "rm -rf TMP"
    input:
        tuple val(meta ),path(vcf),path(tbi)
        tuple val(meta2),path(af_file),path(af_idx)
        tuple val(meta3),path(estimate_af),path(estimate_af_idx)
        tuple val(meta4),path(genetic_maps)
        tuple val(meta5),path(samples_file)
        tuple val(meta6),path(region_file)
    output:
        tuple val(meta),path("*.tsv"),emit:regions
        path("versions.yml"),emit:versions
    script:
        def prefix = task.ext.prefix?:"${meta.id}.roh"
        def args1 = task.ext.args1?:""
        def estimate_tag = task.ext.estimate_tag?:"GT"
        def format_out = task.ext.format_out?:"r"
        def suffix = "tsv"
    """
    mkdir -p TMP

    bcftools roh \\
            ${args1} \\
            --threads ${task.cpus} \\
            ${genetic_maps?"--genetic-map  ${genetic_maps}":""} \\
            ${samples_file?"--samples-file ${samples_file}":""} \\
            ${region_file ?"--regions-file ${region_file}":""} \\
            ${af_file ?"--AF-file ${af_file}":""} \\
            ${estimate_af ?"--estimate-AF ${estimate_tag},${estimate_af}":""} \\
            -O "${format_out}" \\
            -o "TMP/jeter.${suffix}" \\
            "${vcf}"

mv TMP/jeter.${suffix} ./${prefix}.${suffix}

cat << END_VERSIONS > versions.yml
"${task.process}":
	bcftools: "\$(bcftools version | awk '(NR==1) {print \$NF;}')"
END_VERSIONS
    """

stub:
    def prefix = task.ext.prefix?:"${meta.id}.roh"
"""
touch versions.yml ${prefix}.tsv
"""
}
