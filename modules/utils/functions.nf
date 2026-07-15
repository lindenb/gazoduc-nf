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

// import static org.fusesource.jansi.Ansi.Color 

//static java.util.Set<String> __warnings = new java.util.HashSet<>();


/** return boolean from hasmap */
def getBoolean(meta,key) {
	if(!meta.containsKey(key)) return false;
	return parseBoolean(meta.get(key));
	}


def parseBoolean(def o) {
	if(o == null)  {
		def msg =  "cannot convert null to boolean";
	        log.warn(msg);
        	throw new IllegalArgumentException(msg);
		}
	if((o instanceof java.lang.Boolean)) {
		return o;
		}
	def s= "${o}"
	s= s.trim().toLowerCase();
	if(s.equals("true")) return true;
	if(s.equals("yes")) return true;
	if(s.equals("on")) return true;
	if(s.equals("t")) return true;
	if(s.equals("y")) return true;
	if(s.equals("1")) return true;

	if(s.equals("false")) return false;
	if(s.equals("no")) return false;
	if(s.equals("off")) return false;
	if(s.equals("f")) return false;
	if(s.equals("n")) return false;
	if(s.equals("0")) return false;
	exit(-1, "parseBoolean: I saw a parameter Doesn't look like a boolean : ["+ s + "]");
	}


def getKeyValue(meta,key,defValue) {
	if(!meta.containsKey(key)) {
		log.warn1("meta doesn't contains key \""+key+"\". Using default:\""+defValue+"\".",firstOnly: true);
		}
	return meta.getOrDefault(key,defValue);
	}


def isBlank(def s) {
	return s==null || s.trim().isEmpty() || s.equals(".");
	}

def isUrl(def o) {
	if(o==null) return false;
	if(o instanceof java.net.URL) return true;
	def s = "${o}";
	if(s.startsWith("https://") || s.startsWith("http://") || s.startsWith("ftp://")) return true;
	return false;
	}
/*
String assertKnownReference(String reference) {
	if(isHg19(reference)) return reference;
	if(isHg38(reference)) return reference;
	throw new IllegalArgumentException("reference '${reference}' is unknown (or I cannot guess it from it's name). Currently supported references are defined in 'modules/utils/functions.nf'");
	}

String getUcscBuildName(String reference) {
	if(isHg19(reference)) return "hg19";
	if(isHg38(reference)) return "hg38";
	return "undefined";
	}

String getGencodeGtfUrl(String reference) {
	if(isHg19(reference)) return "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_40/GRCh37_mapping/gencode.v40lift37.annotation.gtf.gz";
	if(isHg38(reference)) return "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_40/gencode.v40.annotation.gtf.gz";
	return "undefined";
	}

def getGencodeGff3Url(String reference) {
	if(isHg19(reference)) return "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_40/GRCh37_mapping/gencode.v40lift37.annotation.gff3.gz";
	if(isHg38(reference)) return "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_40/gencode.v40.annotation.gff3.gz";
	return "undefined";
	}
*/

def assertTrue(def b,def msg) {
	if(!b) exit(-1,"assertion failed: (${msg})");
	}


void assertFalse(def b,def msg) {
	assertTrue(!b,msg);
	}

def assertNotEmpty(def s,def msg) {
	if(s==null || s.trim().isEmpty()) exit(è1,"Null or empty parameter:"+(msg==null?"a param is null":msg));
	return s;
	}

def assertFileExists(def f,def msg) {
	def fstr = f==null?null:"${f}";
	if(isBlank(fstr)) exit(-1,"Missing file ("+fstr+"):"+msg==null?"a param is null":msg);
	def file = new java.io.File(fstr);
	if(!file.exists()) exit(-1,"Missing File ("+fstr+"):"+(msg==null?"file is missing.":msg));
	return f;
	}


def hasFeature(Map meta,String v) {
        def disableFeatures = getKeyValue(meta,"disableFeatures","");
        if((disableFeatures instanceof java.lang.Boolean)) return true;
        def tokens = disableFeatures.split("[, ;]+");
        for(String t: tokens) {
                t= t.trim();
                if(t.equalsIgnoreCase(v)) {
                        log.warn(v+" is disabled.");
                        return false;
                        }
                }
        return true;
        }

/*
def getClassTaxonomy(def f) {
	if(f==null) return "null";
	def s="";
	def o = f.getClass();
	if(o==null) return "null";
	do {
		s+= o.getName()+";";
		o = o.getSuperclass();
		} while(o!=null && !(o.equals(java.lang.Object.class)));
	return s;
	}
*/


def toAbsolutePath(def f) {
	if(f==null) throw new IllegalArgumentException("null path");
	if((f instanceof org.codehaus.groovy.runtime.GStringImpl)) {
		f = "${f}"
		}
	if((f instanceof String)) {
		if(!f.startsWith(java.io.File.separator)) throw new IllegalArgumentException("Not an absolute path:\""+f+"\"");
		return f;
		}
	if((f instanceof java.io.File)) return java.io.File.class.cast(f).getAbsolutePath();
	if((f instanceof java.nio.file.Path)) return java.nio.file.Path.class.cast(f).toAbsolutePath().toString();
	
	exit(-1,"Cannot convert "+f+" to path. ("+getClassTaxonomy(f)+")");
	}


def removeCommonSuffixes(def s) {
	def L = [
		".gz",".txt",".csv",".idx",".tbi",".list",".tmp",".bgz",".zip",".tar",
		".bed",".interval_list",
		".vcf",".bcf",
		".fa",".fasta",".fna",
		".bam",".cram",".bai",".csi",".crai",
		".gtf",".gff",".gff3",
		".fq",".fastq",".ora"
		]
	def done = false;
	while(!done) {
		done = true;
		for(String x:L) {
			if(x.length()< s.length() && s.toLowerCase().endsWith(x)) {
				done=false;
				s=s.substring(0,s.length()-x.length());
				}
			}
		}
	return s;
	}

/*
java.util.Map<String,Object> readContigFile(def f) {
	final java.util.Map<String,Object> hash = new HashMap<>();
	java.io.File fin = new java.io.File(toAbsolutePath(f));
	try(FileReader fr =new FileReader(fin)) {
		java.util.Properties props = new java.util.Properties();
		props.load(fr);
		hash.putAll(props);
		}
	catch(Throwable err) {
		log.warn(err.getMessage());
		err.printStackTrace();
		throw err;
		}
	return hash;
	}

String jvarkit(s) {
        return "\${JVARKIT_DIST}/"+s+".jar";
        }
*/

def escapeXml(def s) {
	def sb= new java.lang.StringBuilder(s.length());
	for(int i=0;i< s.length();i++) {
		def c = s.charAt(i);
		switch(c) {
			case '<': sb.append("&lt;");break;
			case '>': sb.append("&gt;");break;
			case '"': sb.append("&quot;");break;
			case '\'': sb.append("&apos;");break;
			case '&': sb.append("&amp;");break;
			default: sb.append(c);break;
			}
		}
	return sb.toString();
	}


void _dumpParams(final int level,final String margin, final java.util.Map map, java.lang.Appendable out) {
	 def fmt = org.fusesource.jansi.Ansi.ansi()
	for(Object k: map.keySet()) {
		final Object v = map.get(k);
		out.append(margin);
		out.append(" + ");

		//fmt = fmt.fg(Color.GREEN);
		out.append(k.toString());

		//fmt = fmt.fg(Color.DEFAULT)	

		out.append(" : ");
		if(v instanceof Map) {
			if(level==0 && k.equals("genomes")) {
				out.append(" (hidden) ....\n");
				}
			else {
				out.append("\n");
				_dumpParams(level+1, margin+"    ",(Map)v, out);
				}
			}
		else
			{
			out.append(String.valueOf(v));
			out.append("\n");
			}
		}
	}

void dumpParams(final java.util.Map map) {
	System.out.println("# Params:");
	_dumpParams(0,"",map,System.out);
	System.out.println();
	}

String paramsToString(final java.util.Map map) {
	StringBuilder sb = new StringBuilder();
	_dumpParams(0,"",map,sb);
	sb.append("\n");
	return sb.toString();
	}


Object slurpJsonFile(f) {
	if(f instanceof nextflow.processor.TaskPath) {
		return slurpJsonFile(f.toRealPath())
		}
	def slurper = new groovy.json.JsonSlurper();
	return slurper.parse(f)
	}


Map assertKeyExists(final Map hash,final String key) {
    if(hash[key]==null) throw new IllegalArgumentException("no key '${key}' in ${hash}.");
    return hash;
}

boolean testKeyExistsAndNotEmpty(final Map hash,final String key) {
  def value = hash.get[key];
  if(value==null || value.isEmpty() || value.equals(".")) return false;
  return true;
}

Map assertKeyExistsAndNotEmpty(final Map hash,final String key) {
    assertKeyExists(hash,key);
    def value = hash[key];
    if(value==null || value.isEmpty()) throw new IllegalArgumentException("empty ${key}'in ${hash}");
    return hash;
}

Map assertKeyMatchRegex(final Map hash,final String key,final String regex) {
    assertKeyExists(hash,key);
    def value = hash.get(key);
    if(!value.matches(regex)) throw new IllegalArgumentException(" ${key}'in ${hash} doesn't match regex '${regex}'.");
    return hash;
  }

/** return true if error looks like at error from the cluster, not from the script itself */
boolean isClusterError(task) {
	if(task==null) return false;
	if(task.previousException == null) return false;
	String s = task.previousException.message;
	if(s.startsWith("Error submitting process ") && s.endsWith("for execution")) {
		return true;
		}
	return false;
	}

/** called by 'makeKey' below, private use  */
void _makeKey(digest,o) {   
    if(o==null) {
        digest.update((byte)0);
        }
    else if(o instanceof List) {
        digest.update((byte)'[');
        for(int i=0;i< o.size();i++) {
            _makeKey(digest,o[i]);
            if(i>0) digest.update((byte)',');
        }
       digest.update((byte)']');
    } else if(o instanceof Map) {
        def keys = o.keySet().sort()
        digest.update((byte)'[');
        for(int i=0;i< keys.size();i++) {
            _makeKey(digest,keys[i]);
             digest.update((byte)':');
             _makeKey(digest,o.get(keys[i]));
            if(i>0) digest.update((byte)',');
        }
       digest.update((byte)']');
    } else if(o instanceof java.lang.String) {
            digest.update(o.getBytes("UTF-8"));
    } else if(o instanceof java.lang.Number || o instanceof java.lang.Boolean) {
		_makeKey(digest,o.getClass().toString());
        _makeKey(digest,o.toString());
    } else if(o instanceof java.nio.file.Path) {
		   _makeKey(digest,o.getClass().toString());
           if(workflow.stubRun && !o.exists())
		{
		 _makeKey(digest,o.toString());
		}
	    else
		{
	           _makeKey(digest,o.toRealPath().toString());
		}
    } else {
       throw new IllegalArgumentException("cannot invoke _makeKey with class=${o.getClass()}");
    }
}

/** convert a java/groovy object to a md5 checksum */
String makeKey(o) {
    java.security.MessageDigest md5 = java.security.MessageDigest.getInstance("MD5");
    _makeKey(md5,o);
    java.math.BigInteger bigInt = new java.math.BigInteger(1, md5.digest());
    String s= "K"+bigInt.toString(16);
    return s;
}


/** test if a file contains a data after uncompressing if needed */
boolean isEmptyGz(def p) {
        if(workflow!=null && workflow.stubRun==true) return false;
	verify(p!=null,"isEmptyGZ: p is null?");
        if(!(p instanceof java.nio.file.Path)) {
            throw new IllegalArgumentException("expected a path for ${p} but got ${p.class}");
            }
        if(!java.nio.file.Files.exists(p)) {
            throw new java.io.FileNotFoundException("not found ${p}");
            }
        if(p.getFileName().toString().toLowerCase().endsWith(".gz")) {
            try (java.util.zip.GZIPInputStream in = new  java.util.zip.GZIPInputStream(java.nio.file.Files.newInputStream(p)) ) {
                return in.read()==-1;
                }
            }
        else
            {
            try (java.io.InputStream in = java.nio.file.Files.newInputStream(p)) {
                return in.read()==-1;
                }
            }
        }


/** flat map by array index */
List flatMapByIndex(L0,index) {
	verify(L0!=null,"flatMapByIndex L0 is null");
	verify((L0 instanceof List),"flatMapByIndex should be a List ${L0.class}");
	verify(index>=0 && index<L0.size() , "flatMapByIndex index=0<=${index}<${L0.size()}. out or range");
	def pivot = L0[index];
	verify((pivot instanceof List), "flatMapByIndex index in ${L0}. pivot is NOT a list ${pivot.class}");

	try {
	def L1 = [];
	for(int i=0;i< pivot.size();i++) {
		def L2=[];
		for(int j=0;j< L0.size();j++) {
			def value = null;
			if(j==index) {
				value = pivot[i];
				}
			else
				{
				value = L0[j];
				}
			L2.add(value==null?null:(value instanceof java.lang.Cloneable?value.clone():value));
			}
		L1.add(L2);
		}
	return L1;
	} catch(Throwable err) {
		log.warn("flatMapByIndex: ${err}");
		throw err;
		}
	}

/** split file/index using the htslib method . If found return array with two elements (file/index) or one element (file) */
List htslibSplitIndex(String fname) {
	String delim = "##idx##";
	int i = fname.indexOf(delim);
	if(i<1) return [fname];
	String f1 = fname.substring(0,i);
	String f2 = fname.substring(i+delim.length());
	return [f1,f2];
}


/** extract sample from illumina fastq name : e.g. S1_S10_L008_R2_001.fastq.ora -> S1 */
Map extractIlluminaName(String f) {
	try {
		f = file(f).name;
        // _S\\d_L\\d+_R\\d_\\d+
		java.util.regex.Pattern pattern = java.util.regex.Pattern.compile("^(.*)_(S\\d+)_(L\\d+)_(R\\d)_(\\d+)\\.(fq|fastq)(\\.(ora|gz))?");
		java.util.regex.Matcher matcher = pattern.matcher(f);
		if(!matcher.find()) return null;
		
		String sn = matcher.group(1);
		verify(sn.indexOf("/")==-1,"Whattt ? ${f}");
		return [
			id: sn,
			sample: sn,
			index : matcher.group(2),
			lane: matcher.group(3),
			side : matcher.group(4),
			split :  matcher.group(5)
			];
            
		}
	catch(Throwable err) {
		err.printStackTrace();
		log.warn("cannot extractORASampleName "+f+" "+err.getMessage());
		return null;
		}
	}

/** assertion checker */
boolean verify(boolean t, String msg) {
	if(t) return true;
	log.warn(String.valueOf(msg));
	throw new IllegalStateException(String.valueOf(msg));
	}

/** media https://stackoverflow.com/a/44376148/58082 */
def median(data) {
    def copy = data.toSorted()
    def middle = data.size().intdiv(2)

    // you can omit the return in groovy for the last statement
    data.size() % 2 ? copy[middle] : (copy[middle - 1] + copy[middle]) / 2
   }


List _extractDict(Path fai) {
	def L = [];
	fai.withReader {
		String line
		while( line = it.readLine() ) {
			def tokens = line.split("[\t]");
			L.add(tokens[0]+"\t"+tokens[1]);
			}
		}
	return L;
	}

boolean isSameFai(Path fai1, Path fai2) {
	return _extractDict(fai1).equals(_extractDict(fai2));
	}


void runOnComplete(def wf) {
wf.onComplete {
    println ( wf.success ? """
        Pipeline execution summary
        ---------------------------
        Completed at: ${wf.complete}
        Duration    : ${wf.duration}
        Success     : ${wf.success}
        workDir     : ${wf.workDir}
        exit status : ${wf.exitStatus}
        """ : """
        Failed: ${wf.errorReport}
        exit status : ${wf.exitStatus}
        """
    )
}
}
