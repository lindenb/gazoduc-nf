<?xml version='1.0'  encoding="ISO-8859-1"?>
<xsl:stylesheet	
	xmlns:xsl='http://www.w3.org/1999/XSL/Transform'
	xmlns="http://www.w3.org/2000/svg"
	xmlns:dc="http://purl.org/dc/elements/1.1/"
	xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
	xmlns:x="http://exslt.org/dates-and-times"
	version='1.0'
    > 
<xsl:output method="xml" encoding="UTF-8" indent="yes" />

<xsl:param name="width">800</xsl:param>
<xsl:param name="height">300</xsl:param>
<xsl:param name="title">plot</xsl:param>
<xsl:param name="ylab">values</xsl:param>
<xsl:param name="min_y"></xsl:param>
<xsl:param name="max_y"></xsl:param>
<xsl:param name="shape">rect</xsl:param>

<xsl:variable name="miny">
  <xsl:choose>
  		<xsl:when test="string-length($min_y) &gt; 0">
  			<xsl:value-of select="number($min_y)"/>
  		</xsl:when>
  		<xsl:otherwise>
			  <xsl:for-each select="/bed/body/rec|/bed/body/contig/row/rec">
				<xsl:sort select="@y" data-type="number" order="ascending" />
				<xsl:if test="position() = 1">
				  <xsl:value-of select="number(@y)" />
				</xsl:if>
			  </xsl:for-each>
		</xsl:otherwise>
</xsl:choose>
</xsl:variable>

<xsl:variable name="maxy">
  <xsl:choose>
  		<xsl:when test="string-length($max_y) &gt; 0">
  			<xsl:value-of select="number($max_y)"/>
  		</xsl:when>
  		<xsl:otherwise>
			  <xsl:for-each select="/bed/body/rec|/bed/body/contig/row/rec">
				<xsl:sort select="@y" data-type="number" order="descending" />
				<xsl:if test="position() = 1">
				  <xsl:value-of select="number(@y)" />
				</xsl:if>
			  </xsl:for-each>
		</xsl:otherwise>
</xsl:choose>
</xsl:variable>


<xsl:template match="/">
<svg xmlns="http://www.w3.org/2000/svg"
	width="{number($width)+200}"
	height="{number($height)+200}"
	>
<title><xsl:value-of select="$title"/></title>
<metadata>
   <rdf:RDF >
       <rdf:Description about="#">
       		<dc:creator>Pierre Lindenbaum</dc:creator>
       		<dc:date><xsl:value-of select="x:date-time()"/></dc:date>
       		<dc:title>Manhattan plot</dc:title>
       </rdf:Description>
   </rdf:RDF>
</metadata>
<xsl:comment>MINY <xsl:value-of select="$miny"/></xsl:comment>
<xsl:comment>MAXY <xsl:value-of select="$maxy"/></xsl:comment>
 <defs>
    <linearGradient id="grad0" x1="0%" x2="0%" y1="0%" y2="100%">
      <stop offset="0%" stop-color="floralwhite" />
      <stop offset="100%" stop-color="white" />
    </linearGradient>
  </defs>

 <defs>
    <linearGradient id="grad1" x1="0%" x2="0%" y1="0%" y2="100%">
      <stop offset="0%" stop-color="lightgray" />
      <stop offset="100%" stop-color="white" />
    </linearGradient>
  </defs>

<style>
rect.frame{
	fill:none;
	stroke:slategrey;
	}
rect.contig0 {
	stroke:lightgray;
	fill:url(#grad0);
	}
rect.contig1 {
	stroke:lightgray;
	fill:url(#grad1);
	}
text.contiglabel {
	font-size:8px;
	}
text.maintitle {
	font-size:24px;
	text-anchor:middle;
	}
text.subtitle {
	font-size:12px;
	text-anchor:middle;
	}
.pt {
	fill:green;
	stroke:orange;
	opacity:0.5;
	}
line.tick {
	stroke:gray;
	stroke-dasharray: 2 10; 
	}
text.tick {
	text-anchor:end;
	font-size:10px;
	stroke:none;
	fill:gray
	}
text.ylab {
	text-anchor:end;
	font-size:10px;
	stroke:none;
	fill:gray
	}
</style>

<text x="{100 + (number($width) div 2.0)}" y="50" class="maintitle">
	<xsl:value-of select="$title"/>
</text>

<g transform="translate(100,100)">



<xsl:apply-templates select="bed"/>

<rect width="{number($width)}"  height="{number($height)}" x="0" y="0" class="frame"/>
 
</g>
</svg>
</xsl:template>


<xsl:template match="bed">
<xsl:apply-templates select="header/dictionary"/>

<xsl:comment>Y axis</xsl:comment>
<g>
<xsl:call-template name="Ytick">
	<xsl:with-param name="f">0.0</xsl:with-param>
</xsl:call-template>

<xsl:call-template name="Ytick">
	<xsl:with-param name="f">0.1</xsl:with-param>
</xsl:call-template>

<xsl:call-template name="Ytick">
	<xsl:with-param name="f">0.2</xsl:with-param>
</xsl:call-template>

<xsl:call-template name="Ytick">
	<xsl:with-param name="f">0.3</xsl:with-param>
</xsl:call-template>

<xsl:call-template name="Ytick">
	<xsl:with-param name="f">0.4</xsl:with-param>
</xsl:call-template>

<xsl:call-template name="Ytick">
	<xsl:with-param name="f">0.5</xsl:with-param>
</xsl:call-template>

<xsl:call-template name="Ytick">
	<xsl:with-param name="f">0.6</xsl:with-param>
</xsl:call-template>

<xsl:call-template name="Ytick">
	<xsl:with-param name="f">0.7</xsl:with-param>
</xsl:call-template>

<xsl:call-template name="Ytick">
	<xsl:with-param name="f">0.8</xsl:with-param>
</xsl:call-template>

<xsl:call-template name="Ytick">
	<xsl:with-param name="f">0.9</xsl:with-param>
</xsl:call-template>

<xsl:call-template name="Ytick">
	<xsl:with-param name="f">1.0</xsl:with-param>
</xsl:call-template>

<text class="ylab" x="0" y="0">
	<xsl:attribute name="transform">
		<xsl:text>translate(</xsl:text>
		<xsl:value-of select="number($width) + 10.0"/>
		<xsl:text>,</xsl:text>
		<xsl:value-of select="number($height) div 2.0"/>
		<xsl:text>) rotate(90)</xsl:text>
	</xsl:attribute>
	<xsl:value-of select="$ylab"/>
	<title><xsl:value-of select="$ylab"/></title>
</text>

</g>

<xsl:comment>BEGIN RECORDS</xsl:comment>
<xsl:apply-templates select="body/rec|body/contig/row/rec"/>
<xsl:comment>END RECORDS</xsl:comment>

<text class="subtitle">
	<xsl:attribute name="x">
		<xsl:value-of select="number($width) div 2.0"/>
	</xsl:attribute>

	<xsl:attribute name="y">
			<xsl:value-of select="number($height) + 24 "/>
	</xsl:attribute>
	<xsl:value-of select="header/dictionary/@build"/>
</text>
</xsl:template>

<xsl:template match="dictionary">
<xsl:comment>Dictionary / Chromosomes </xsl:comment>
<g id="dictionary">
<xsl:apply-templates select="sequence"/>
</g>
</xsl:template>


<xsl:template match="sequence">
<g>
	
	<rect y="0" height="{number($height)}">
		<xsl:attribute name="x">
			<xsl:value-of select="number(@f1)*number($width)"/>
		</xsl:attribute>
		<xsl:attribute name="width">
			<xsl:value-of select="(number(@f2)-number(@f1))*number($width)"/>
		</xsl:attribute>
		<xsl:attribute name="class">
			<xsl:text>contig</xsl:text>
			<xsl:value-of select="@index mod 2"/>
		</xsl:attribute>
		<title>
			<xsl:value-of select="@name"/>
		</title>
	</rect>
	
	<text x="0" y="0" class="contiglabel">
		<xsl:attribute name="transform">
		<xsl:text>translate(</xsl:text>
			<xsl:value-of select="((number(@f2) + number(@f1)) div 2.0)*number($width)"/>
			<xsl:text>,-10) rotate(-45)</xsl:text>
			
			
			
			
		</xsl:attribute>
		<xsl:value-of select="@name"/>
	</text>
	
</g>
</xsl:template>


<xsl:template match="rec" >
<xsl:variable name="y" select="number(@y)"/>
<xsl:if test="number(@y) &gt;= number($miny) and number(@y) &lt;= number($maxy)">
	<xsl:choose>
		<xsl:when test="/bed/header/dictionary/@build = 'GRCh38' or /bed/header/dictionary/@build = 'hg38'">
			<a target="_blank">
				<xsl:attribute name="href">
					<xsl:text>https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&amp;position=</xsl:text>
					<xsl:value-of select="@contig"/>
					<xsl:text>:</xsl:text>
					<xsl:value-of select="number(@start)+1"/>
					<xsl:text>-</xsl:text>
					<xsl:value-of select="number(@end)"/>
				</xsl:attribute>
				<xsl:apply-templates select="." mode="shape"/>
			</a>
		</xsl:when>
		<xsl:when test="/bed/header/dictionary/@build = 'GRCh37' or /bed/header/dictionary/@build = 'hg19'">
			<a target="_blank">
				<xsl:attribute name="href">
					<xsl:text>https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg19&amp;position=</xsl:text>
					<xsl:value-of select="@contig"/>
					<xsl:text>:</xsl:text>
					<xsl:value-of select="number(@start)+1"/>
					<xsl:text>-</xsl:text>
					<xsl:value-of select="number(@end)"/>
				</xsl:attribute>
				<xsl:apply-templates select="." mode="shape"/>
			</a>
		</xsl:when>
		<xsl:otherwise>
			<xsl:apply-templates select="." mode="shape"/>
		</xsl:otherwise>
	</xsl:choose>
</xsl:if>
</xsl:template>

<xsl:template match="rec" mode="shape">
<xsl:choose>
	<xsl:when test="$shape = 'rect'">
		<xsl:apply-templates select="." mode="rect"/>
	</xsl:when>
	<xsl:otherwise>
		<xsl:apply-templates select="." mode="circle"/>
	</xsl:otherwise>
</xsl:choose>
</xsl:template>


<xsl:template match="rec" mode="rect">

<rect class="pt" height="5">
	<xsl:attribute name="x">
		<xsl:value-of select="number(@f1)*number($width)"/>
	</xsl:attribute>
	<xsl:attribute name="y">
                <xsl:call-template name="Ypix">
                        <xsl:with-param name="y">
                                <xsl:value-of select="number(@y)"/>
                        </xsl:with-param>
                </xsl:call-template>
	</xsl:attribute>
	<xsl:attribute name="width">
		<xsl:value-of select="(number(@f2)*number($width)) - (number(@f1)*number($width))"/>
	</xsl:attribute>
	<xsl:apply-templates select="." mode="title"/>
</rect>

</xsl:template>

<xsl:template match="rec" mode="circle">
<g>
<circle r="5" class="pt">
	<xsl:attribute name="cx">
		<xsl:value-of select="((number(@f2) + number(@f1)) div 2.0)*number($width)"/>
	</xsl:attribute>
	<xsl:attribute name="cy">
		<xsl:call-template name="Ypix">
			<xsl:with-param name="y">
				<xsl:value-of select="number(@y)"/>
			</xsl:with-param>
		</xsl:call-template>
	</xsl:attribute>
	<xsl:apply-templates select="." mode="title"/>
</circle>
<xsl:if test="string-length(label) &gt; 0">
<text class="label">
	<xsl:attribute name="x">
                <xsl:value-of select="3 + ((number(@f2) + number(@f1)) div 2.0)*number($width)"/>
        </xsl:attribute>
	<xsl:attribute name="y">

                <xsl:call-template name="Ypix">
                        <xsl:with-param name="y">
                                <xsl:value-of select="number(@y)"/>
                        </xsl:with-param>
                </xsl:call-template>


        </xsl:attribute>
	<xsl:value-of select="label"/>
</text>
</xsl:if>
</g>
</xsl:template>

<xsl:template match="rec" mode="title">
	<title>
		<xsl:value-of select="@contig"/>
		<xsl:text>:</xsl:text>
		<xsl:value-of select="number(@start)+1"/>
		<xsl:if test="number(@start)+1 != number(@end)">
			<xsl:text>-</xsl:text>
			<xsl:value-of select="@end"/>
		</xsl:if>
		<xsl:text> </xsl:text>
		<xsl:value-of select="@y"/>
	</title>
</xsl:template>

<xsl:template name="Ypix">

<xsl:param name="y"/>
<xsl:value-of select="(1.0 - 0.9*((number($y) - $miny ) div (number($maxy) - number($miny)))) * number($height)"/>


</xsl:template>


<xsl:template name="Ytick">
<xsl:param name="f"/>
<xsl:variable name="value">
	<xsl:value-of select="number($miny) + (number($maxy) - number($miny)) * number($f)"/>
</xsl:variable>

<xsl:variable name="y">
<xsl:call-template name="Ypix">
		<xsl:with-param name="y">
				<xsl:value-of select="$value"/>
			</xsl:with-param>
		</xsl:call-template>
</xsl:variable>

<line x1="-5" y1="{$y}" x2="{$width}" y2="{$y}" class="tick"/>
<text x="-7" y="{$y}" class="tick">
<xsl:value-of select="$value"/>
</text>


</xsl:template>

</xsl:stylesheet>

