<?xml version='1.0'  encoding="ISO-8859-1"?>
<xsl:stylesheet	
		xmlns:xsl='http://www.w3.org/1999/XSL/Transform'
	version='1.0'
    > 
<xsl:output method="text" encoding="UTF-8" />


<xsl:template match="/">
<xsl:apply-templates select="array"/>
</xsl:template>


<xsl:template match="array">
<xsl:variable name="c">X.Y.discordant	X.Y.other_discordant	X.Y.splitread	X.Y.splitread_discordant	X.Y.splitread_other_discordant</xsl:variable>
<xsl:variable name="left" select="translate($c,'Y','L')"/>
<xsl:variable name="right" select="translate($c,'Y','R')"/>
<xsl:variable name="b">X.chrom	X.start	X.end	X.interval	X.length	X.mean_depth	X.mean_mapq	X.insertion	X.href	<xsl:value-of select="$left"/><xsl:text>	</xsl:text><xsl:value-of select="$right"/></xsl:variable>
<xsl:variable name="bnd1" select="translate($b,'X','A')"/>
<xsl:variable name="bnd2" select="translate($b,'X','B')"/>

<xsl:text>#</xsl:text>
<xsl:value-of select="$bnd1"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="$bnd2"/>
<xsl:text>	sample	bam	reference	build
</xsl:text>
<xsl:apply-templates select="object"/>
</xsl:template>

<xsl:template match="object">
<xsl:apply-templates select="object[@name='bnd1']"/>
<xsl:text>	</xsl:text>
<xsl:apply-templates select="object[@name='bnd2']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="./string[@name='sample']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="./string[@name='bam']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="./string[@name='reference']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="./string[@name='build']"/>
<xsl:text>
</xsl:text>
</xsl:template>



<xsl:template match="object[@name='bnd1' or @name='bnd2']" >
<xsl:value-of select="string[@name='chrom']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="number[@name='start']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="number[@name='end']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="string[@name='interval']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="number[@name='length']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="number[@name='mean_depth']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="number[@name='mean_mapq']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="number[@name='insertions']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="string[@name='href']"/>
<xsl:text>	</xsl:text>
<xsl:apply-templates select="object[@name='left']"/>
<xsl:text>	</xsl:text>
<xsl:apply-templates select="object[@name='right']"/>
</xsl:template>

<xsl:template match="object[@name='left' or @name='right']" >
<xsl:value-of select="number[@name='discordant']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="number[@name='other_discordant']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="number[@name='splitread']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="number[@name='splitread_discordant']"/>
<xsl:text>	</xsl:text>
<xsl:value-of select="number[@name='splitread_other_discordant']"/>
</xsl:template>

</xsl:stylesheet>

