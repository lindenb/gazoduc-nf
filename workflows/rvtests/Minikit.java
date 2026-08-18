import java.io.PrintWriter;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;


import com.beust.jcommander.Parameter;
import com.github.lindenb.jvarkit.bed.BedLineReader;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.lang.CharSplitter;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.so.SequenceOntologyTree;
import com.github.lindenb.jvarkit.util.vcf.predictions.AnnPredictionParser;
import com.github.lindenb.jvarkit.util.vcf.predictions.AnnPredictionParserFactory;
import com.github.lindenb.jvarkit.lang.StringUtils;

import htsjdk.samtools.util.CoordMath;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.IntervalTreeMap;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFIterator;
import htsjdk.variant.vcf.VCFIteratorBuilder;



public class Minikit extends Launcher {
	private static final Logger LOG = Logger.of( Minikit.class);
    @Parameter(names={"--windows"},description="win-size,win-shift,win-size,win-shift,...")
    private String windows_str="";
    @Parameter(names={"--bed"},description="atac bed CHROM/START/END/TITLE")
    private Path atacBedFile = null;
    
    private static class SlidingWindow {
    	int win_size;
    	int win_shift;
    	String getName() {
    		return "sliding_"+win_size+"_"+win_shift;
    		}
    	}
    
    private String fixContig(String ctg) {
    	if(ctg.startsWith("chr")) return ctg.substring(3);
    	return ctg;
    	}
    private boolean isValidContig(final String ctg) {
    	return ctg!=null && ctg.matches("(chr)?[0-9XY]+");
    	}

	private String makeKey(final String type,final String name) {
		return type+"."+name;
	}


    @Override
    public int doWork(final List<String> args) {
	         final IntervalTreeMap<List<Interval>> intervalTreeMapATAC = new IntervalTreeMap<>();
	         final List<SlidingWindow> slidingWindows = new ArrayList<>();

            try
                    {
            		/** read ATAC seq BED FILE */
            		if(this.atacBedFile!=null) {
            			 try(BedLineReader br = new BedLineReader(this.atacBedFile)) {
                             br.stream()
                             		.filter(T->isValidContig(T.getContig()))
                             		.map(T->{
										String t= T.getOrDefault(3, "");
										if(StringUtils.isBlank(t) || t.equals(".")) {
											t= fixContig(T.getContig())+":"+T.getStart()+"-"+T.getEnd();
											}
										return new Interval(fixContig(T.getContig()),T.getStart(),T.getEnd(),false,t);
										})
                                    .forEach(RGN->{
                                             List<Interval> L = intervalTreeMapATAC.get(RGN);
                                             if(L==null) {
                                                     L = new ArrayList<>();
                                                     intervalTreeMapATAC.put(RGN,L);
                                                     }
                                             L.add(RGN);
                                     });
                             }
                     	}
            		if(!StringUtils.isBlank(this.windows_str)) {
						final String[] tokens = CharSplitter.COMMA.split(this.windows_str.trim());
						if(tokens.length%2!=0) {
							LOG.error("extpected %2==0 number of tokens in "+this.windows_str);
							return -1;
							}
						
						for(int i=0;i+1< tokens.length;i+=2) {
							final SlidingWindow w = new SlidingWindow();
							w.win_size= Integer.parseInt(tokens[i+0]);
							w.win_shift= Integer.parseInt(tokens[i+1]);
							slidingWindows.add(w);
							}
						}
            		
                    try(VCFIterator iter = new VCFIteratorBuilder().open(System.in)) {
                        final VCFHeader header = iter.getHeader();
                        SequenceOntologyTree soTree = com.github.lindenb.jvarkit.so.SequenceOntologyTree.getInstance();

                        final AnnPredictionParser annParser = new AnnPredictionParserFactory().header(header).get();

                        final Set<SequenceOntologyTree.Term> altering_terms  =
                        		Arrays.asList("protein_coding","splice_site_variant")
                        		.stream()
                        		.flatMap(T->soTree.getTermByLabel(T).getAllDescendants().stream())
                        		.collect(Collectors.toSet())
                        		;
                        
                        final Set<SequenceOntologyTree.Term> splice_terms  =
                        		Arrays.asList("splice_site_variant")
                        		.stream()
                        		.flatMap(T->soTree.getTermByLabel(T).getAllDescendants().stream())
                        		.collect(Collectors.toSet())
                        		;

                        final Set<SequenceOntologyTree.Term> exon_terms  =
                        		Arrays.asList("exon_variant")
                        		.stream()
                        		.flatMap(T->soTree.getTermByLabel(T).getAllDescendants().stream())
                        		.collect(Collectors.toSet())
                        		;
						
						 final Set<SequenceOntologyTree.Term> intron_terms  =
                        		Arrays.asList("intron_variant")
                        		.stream()
                        		.flatMap(T->soTree.getTermByLabel(T).getAllDescendants().stream())
                        		.collect(Collectors.toSet())
                        		;

						final Set<SequenceOntologyTree.Term> transcript_terms  =
                        		Arrays.asList("transcript_variant")
                        		.stream()
                        		.flatMap(T->soTree.getTermByLabel(T).getAllDescendants().stream())
                        		.collect(Collectors.toSet())
                        		;

                        final Set<SequenceOntologyTree.Term> utr_terms  =
                        		Arrays.asList("UTR_variant")
                        		.stream()
                        		.flatMap(T->soTree.getTermByLabel(T).getAllDescendants().stream())
                        		.collect(Collectors.toSet())
                        		;
                        
	                     try(PrintWriter w = new PrintWriter(System.out)) {
	                        while(iter.hasNext()) {
	                        	final VariantContext ctx= iter.next();
	                        	if(!isValidContig(ctx.getContig())) continue;
	                        	final String variant_id = fixContig(ctx.getContig())+":"+ctx.getStart()+"-"+ctx.getEnd();
	                        	
	                        	
	                        	for(String region_name: intervalTreeMapATAC.getOverlapping(ctx).stream().flatMap(B->B.stream().map(C->C.getName())).collect(Collectors.toSet())) {
	                        		w.println(makeKey("custom_region",region_name)+"\t"+variant_id);
	                        		}
	                        	
	                        	for(SlidingWindow win: slidingWindows) {
	                        		int pos1 = 1 + ctx.getStart()-(ctx.getStart()%win.win_size);
	                        		while(pos1 <= ctx.getEnd()) {
	                        			if(CoordMath.overlaps(ctx.getStart(), ctx.getEnd(), pos1, pos1+win.win_size-1)) {
	                        				w.println(makeKey(win.getName() , "win_"+Math.max(pos1, 1))+"_"+Math.max(pos1+win.win_size-1, 1)+"\t"+variant_id);
	                        				}
	                        			pos1+= win.win_shift;
	                        			}
	                        		}
	                        	
	                        	
	                            for(AnnPredictionParser.AnnPrediction pred: annParser.getPredictions(ctx)) {
	                                final Set<String> types = new HashSet<>();
	                                types.add("all");
	                                final Set<String> names = new HashSet<>();

	                                final  Set<SequenceOntologyTree.Term> vc_terms = pred.getSOTerms();
	
	                                if(vc_terms.stream().anyMatch(T->altering_terms.contains(T))) {
	                                    types.add("protein_altering");
	                                    }
	                                if(vc_terms.stream().anyMatch(T->splice_terms.contains(T))) {
	                                    types.add("splice");
	                                    }
	                                if(vc_terms.stream().anyMatch(T->exon_terms.contains(T))) {
	                                    types.add("exon");
	                                    }
									if(vc_terms.stream().anyMatch(T->intron_terms.contains(T))) {
	                                    types.add("intron");
	                                    }
	                                if(vc_terms.stream().anyMatch(T->utr_terms.contains(T))) {
	                                    types.add("utr");
	                                    }
									if(vc_terms.stream().anyMatch(T->transcript_terms.contains(T))) {
	                                    types.add("transcript");
	                                    }
									
	                                
	                            	final String gene_id =  pred.getGeneId();
	                            	if(!StringUtils.isBlank(gene_id)) {
	                            		names.add(gene_id);
	                            		}
	                            	final String gene_name =  pred.getGeneName();
	                            	if(!StringUtils.isBlank(gene_name)) {
	                            		names.add(gene_name);
	                            		}
	                            	final String feature_id =  pred.getFeatureId();
		                            if(!StringUtils.isBlank(feature_id)) {
	                            		names.add(feature_id);
	                            		}
		                            for(String t: types) {
		                            	for(String n: names) {
	                        				w.println(makeKey(t,n)+"\t"+variant_id);
		                            		}
		                            	}
		                            }
	                        	
	                        	}
	                        w.flush();
                        	}
                		}
                    return 0;
                    }
            catch(final Throwable err)
                    {
                    LOG.error(err);
                    return -1;
                    }
            }


    public static void main(final String[] args)
            {
            new Minikit().instanceMainWithExit(args);
            }
}
