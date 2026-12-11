"""Evidence and sources for the 55 panel genes (Table S2); imported by build_supplement.py."""
CATMAP = "Shiels et al. (2010) Cat-Map"
REVIEW = "Shiels & Hejtmancik (2017)"
PHOTO = "Arshavsky et al. (2002)"
VCYC = "Kiser et al. (2014)"
RETNET = "RetNet (RRID:SCR_012733)"

# gene: (panel, tier, protein and role, evidence type, criteria met, sources, note)
LENS = [
    ("CRYAA", "core", "\u03b1A-crystallin; major lens structural protein and chaperone", "Cataract in humans", "Lens role; lens-restricted; ortholog", f"Litt et al. (1998); {CATMAP}", ""),
    ("CRYBA1", "core", "\u03b2A3/A1-crystallin; lens structural protein", "Cataract in humans and mice", "Lens role; lens-restricted; ortholog", f"{CATMAP}; {REVIEW}", "Full \u03b2A3 form (215 aa) used as reference; taken from cow because the orca (260 aa) and bottlenose dolphin (198 aa) isoforms were not within 2% of 215 aa"),
    ("CRYBA2", "core", "\u03b2A2-crystallin; lens structural protein", "Cataract in humans", "Lens role; lens-restricted; ortholog", "Reis et al. (2013)", ""),
    ("CRYBA4", "core", "\u03b2A4-crystallin; lens structural protein", "Cataract and microphthalmia in humans", "Lens role; lens-restricted; ortholog", "Billingsley et al. (2006)", ""),
    ("CRYBB1", "core", "\u03b2B1-crystallin; lens structural protein", "Cataract in humans", "Lens role; lens-restricted; ortholog", "Mackay et al. (2002)", ""),
    ("CRYBB2", "core", "\u03b2B2-crystallin; lens structural protein", "Cerulean cataract in humans", "Lens role; lens-restricted; ortholog", "Litt et al. (1997)", ""),
    ("CRYBB3", "core", "\u03b2B3-crystallin; lens structural protein", "Cataract in humans", "Lens role; lens-restricted; ortholog", "Riazuddin et al. (2005); Reis et al. (2013)", ""),
    ("BFSP1", "core", "Filensin; beaded-filament protein of lens fibre cells", "Juvenile cataract in humans", "Lens role; lens-restricted; ortholog", "Ramachandran et al. (2007)", ""),
    ("BFSP2", "core", "Phakinin (CP49); beaded-filament protein of lens fibre cells", "Cataract in humans", "Lens role; lens-restricted; ortholog", "Jakobs et al. (2000); Conley et al. (2000)", ""),
    ("MIP", "core", "Aquaporin-0; main membrane protein of lens fibre cells", "Cataract in humans", "Lens role; lens-restricted; ortholog", "Berry et al. (2000)", ""),
    ("LIM2", "core", "MP19/MP20; lens fibre membrane protein", "Cataract in humans; To3 cataract mouse", "Lens role; lens-restricted; ortholog", "Pras et al. (2002)", "173-residue form used as reference (standard in cetaceans and cow)"),
    ("GJA3", "core", "Connexin 46; gap-junction protein of lens fibre cells", "Cataract in humans", "Lens role; lens-restricted; ortholog", "Mackay et al. (1999)", ""),
    ("GJA8", "core", "Connexin 50; gap-junction protein of lens fibre cells", "Cataract in humans", "Lens role; lens-restricted; ortholog", "Shiels et al. (1998)", ""),
    ("LGSN", "core", "Lengsin; lens glutamine-synthetase-like protein without enzyme activity", "Lens-restricted structural protein (no defect study)", "Lens role (structural); lens-restricted; ortholog", "Wyatt et al. (2006); Wyatt et al. (2008)", "Not a cataract gene"),
    ("LENEP", "core", "Lens epithelial protein", "Expression restricted to lens epithelium (no defect study)", "Lens role (structural); lens-restricted; ortholog", "Wen et al. (2000); Wen et al. (2001)", "Not a cataract gene"),
    ("FOXE3", "core", "Forkhead transcription factor of the lens epithelium", "Dysgenetic lens in mice", "Lens role; lens-restricted; ortholog", "Blixt et al. (2000)", ""),
    ("CRYGB", "gamma module", "\u03b3B-crystallin", "Cataract in humans", "Lens role; lens-restricted; ortholog", REVIEW, "Analysed by position in the \u03b3 cluster"),
    ("CRYGC", "gamma module", "\u03b3C-crystallin", "Cataract in humans", "Lens role; lens-restricted; ortholog", "H\u00e9on et al. (1999)", "Analysed by position in the \u03b3 cluster"),
    ("CRYGD", "gamma module", "\u03b3D-crystallin", "Cataract in humans", "Lens role; lens-restricted; ortholog", "H\u00e9on et al. (1999)", "Analysed by position in the \u03b3 cluster"),
    ("CRYGS", "gamma module", "\u03b3S-crystallin", "Cortical cataract in humans", "Lens role; lens-restricted; ortholog", "Sun et al. (2005)", "Separate locus, outside the \u03b3 cluster"),
    ("CRYGF", "gamma module", "\u03b3F-crystallin", "Lens crystallin of the \u03b3 cluster (baseline gene)", "Lens role; lens-restricted; ortholog", "Brakenhoff et al. (1990)", "Pseudogene in humans; included as a baseline"),
    ("CRYGN", "secondary", "\u03b3N-crystallin", "Expressed in lens fibre cells and in retina (no defect study)", "Lens role (expression); not lens-restricted; ortholog", "Wistow et al. (2005)", "Secondary: also expressed in retina"),
    ("HSF4", "secondary", "Heat-shock transcription factor 4; lens fibre differentiation", "Lamellar and Marner cataract in humans", "Lens role; not lens-restricted; ortholog", "Bu et al. (2002)", "Secondary: also active outside the lens"),
    ("TDRD7", "secondary", "Tudor-domain RNA-granule protein", "Cataract and glaucoma in humans and mice; spermatogenesis arrest in mice", "Lens role; not lens-restricted; ortholog", "Lachke et al. (2011)", "Secondary: important role in testis"),
    ("CRYAB", "control", "\u03b1B-crystallin; chaperone expressed throughout the body", "Cataract and myopathy in humans", "Lens role; not lens-restricted; ortholog", f"Berry et al. (2001); {CATMAP}", "Control: expected to stay constrained"),
]
ROD = [
    ("RHO", "Rhodopsin, rod visual pigment", f"{PHOTO}; {RETNET}"),
    ("GNAT1", "Rod transducin \u03b1 subunit", f"{PHOTO}; {RETNET}"),
    ("GNGT1", "Rod transducin \u03b3 subunit", PHOTO),
    ("PDE6A", "Rod cGMP phosphodiesterase \u03b1 subunit", f"{PHOTO}; {RETNET}"),
    ("PDE6B", "Rod cGMP phosphodiesterase \u03b2 subunit", f"{PHOTO}; {RETNET}"),
    ("PDE6G", "Rod cGMP phosphodiesterase \u03b3 subunit", f"{PHOTO}; {RETNET}"),
    ("CNGA1", "Rod cyclic-nucleotide-gated channel \u03b1 subunit", f"{PHOTO}; {RETNET}"),
    ("CNGB1", "Rod cyclic-nucleotide-gated channel \u03b2 subunit; a shorter isoform acts in olfaction", f"H\u00fcttl et al. (2005); Michalakis et al. (2006); {RETNET}"),
    ("SAG", "Rod arrestin", f"{PHOTO}; {RETNET}"),
    ("GRK1", "Rhodopsin kinase", f"{PHOTO}; {RETNET}"),
    ("RCVRN", "Recoverin, calcium-dependent regulator of rhodopsin kinase", PHOTO),
    ("GUCA1A", "Guanylate-cyclase-activating protein 1", f"{PHOTO}; {RETNET}"),
    ("GUCY2D", "Retinal guanylate cyclase 1", f"{PHOTO}; {RETNET}"),
    ("ABCA4", "Photoreceptor retinoid transporter (rim protein)", f"{VCYC}; {RETNET}"),
    ("RPE65", "Retinoid isomerase of the retinal pigment epithelium", f"{VCYC}; {RETNET}"),
    ("LRAT", "Lecithin:retinol acyltransferase", f"{VCYC}; {RETNET}"),
    ("RLBP1", "Cellular retinaldehyde-binding protein", f"{VCYC}; {RETNET}"),
    ("RDH5", "11-cis-retinol dehydrogenase", f"{VCYC}; {RETNET}"),
    ("RGR", "Retinal G-protein-coupled receptor (retinal photoisomerase)", f"{VCYC}; {RETNET}"),
    ("RBP3", "Interphotoreceptor retinoid-binding protein", f"{VCYC}; {RETNET}"),
]
CONE = [
    ("OPN1SW", "Short-wavelength cone opsin", "Meredith et al. (2013)"),
    ("OPN1LW", "Long/middle-wavelength cone opsin", "Meredith et al. (2013)"),
    ("GNAT2", "Cone transducin \u03b1 subunit", "Springer et al. (2016)"),
    ("PDE6C", "Cone cGMP phosphodiesterase \u03b1' subunit", "Springer et al. (2016)"),
    ("PDE6H", "Cone cGMP phosphodiesterase \u03b3 subunit", "Springer et al. (2016)"),
    ("CNGA3", "Cone cyclic-nucleotide-gated channel \u03b1 subunit", "Springer et al. (2016)"),
    ("CNGB3", "Cone cyclic-nucleotide-gated channel \u03b2 subunit", "Springer et al. (2016)"),
    ("ARR3", "Cone arrestin", "McGowen et al. (2020b)"),
    ("GRK7", "Cone opsin kinase", "McGowen et al. (2020b)"),
    ("GUCY2F", "Retinal guanylate cyclase 2", "McGowen et al. (2020b)"),
]

def rows():
    out = [dict(gene=g, panel="Lens", tier=t, role=r, evidence=e, criteria=c, sources=s, note=n) for g, t, r, e, c, s, n in LENS]
    for g, r, s in ROD:
        out.append(dict(gene=g, panel="Light detection", tier="rod and visual cycle", role=r,
                        evidence="Role in rod phototransduction or the visual cycle; retinal disease gene" if "RetNet" in s else "Role in rod phototransduction",
                        criteria="Retinal role; mainly retina/RPE" + ("" if g != "CNGB1" else " (olfactory isoform flagged)") + "; ortholog",
                        sources=s, note="Flagged in advance: olfactory isoform" if g == "CNGB1" else ""))
    for g, r, s in CONE:
        out.append(dict(gene=g, panel="Light detection", tier="cone (positive control)", role=r,
                        evidence="Inactivated in cetaceans (published)", criteria="Positive control", sources=s,
                        note="Expected to be disrupted in many cetaceans"))
    return out

FULL_REFS = [
    "Arshavsky, V. Y., Lamb, T. D., & Pugh, E. N. (2002). G proteins and phototransduction. Annual Review of Physiology, 64, 153\u2013187. https://doi.org/10.1146/annurev.physiol.64.082701.102229",
    "Berry, V., Francis, P., Kaushal, S., Moore, A., & Bhattacharya, S. (2000). Missense mutations in MIP underlie autosomal dominant \u2018polymorphic\u2019 and lamellar cataracts linked to 12q. Nature Genetics, 25, 15\u201317.",
    "Berry, V., et al. (2001). Alpha-B crystallin gene (CRYAB) mutation causes dominant congenital posterior polar cataract in humans. American Journal of Human Genetics, 69, 1141\u20131145.",
    "Billingsley, G., et al. (2006). CRYBA4, a novel human cataract gene, is also involved in microphthalmia. American Journal of Human Genetics, 79, 702\u2013709.",
    "Blixt, \u00c5., et al. (2000). A forkhead gene, FoxE3, is essential for lens epithelial proliferation and closure of the lens vesicle. Genes & Development, 14, 245\u2013254.",
    "Brakenhoff, R. H., Aarts, H. J. M., Reek, F. H., Lubsen, N. H., & Schoenmakers, J. G. G. (1990). Human \u03b3-crystallin genes: A gene family on its way to extinction. Journal of Molecular Biology, 216, 519\u2013532.",
    "Bu, L., et al. (2002). Mutant DNA-binding domain of HSF4 is associated with autosomal dominant lamellar and Marner cataract. Nature Genetics, 31, 276\u2013278.",
    "Conley, Y. P., et al. (2000). A juvenile-onset, progressive cataract locus on chromosome 3q21-q22 is associated with a missense mutation in the beaded filament structural protein-2. American Journal of Human Genetics, 66, 1426\u20131431.",
    "H\u00e9on, E., et al. (1999). The \u03b3-crystallins and human cataracts: A puzzle made clearer. American Journal of Human Genetics, 65, 1261\u20131267.",
    "H\u00fcttl, S., et al. (2005). Impaired channel targeting and retinal degeneration in mice lacking the cyclic nucleotide-gated channel subunit CNGB1. Journal of Neuroscience, 25, 130\u2013138.",
    "Jakobs, P. M., et al. (2000). Autosomal-dominant congenital cataract associated with a deletion mutation in the human beaded filament protein gene BFSP2. American Journal of Human Genetics, 66, 1432\u20131436.",
    "Kiser, P. D., Golczak, M., & Palczewski, K. (2014). Chemistry of the retinoid (visual) cycle. Chemical Reviews, 114, 194\u2013232. https://doi.org/10.1021/cr400107q",
    "Lachke, S. A., et al. (2011). Mutations in the RNA granule component TDRD7 cause cataract and glaucoma. Science, 331, 1571\u20131576.",
    "Litt, M., et al. (1997). Autosomal dominant cerulean cataract is associated with a chain termination mutation in the human beta-crystallin gene CRYBB2. Human Molecular Genetics, 6, 665\u2013668.",
    "Litt, M., et al. (1998). Autosomal dominant congenital cataract associated with a missense mutation in the human alpha crystallin gene CRYAA. Human Molecular Genetics, 7, 471\u2013474.",
    "Mackay, D., et al. (1999). Connexin46 mutations in autosomal dominant congenital cataract. American Journal of Human Genetics, 64, 1357\u20131364.",
    "Mackay, D. S., et al. (2002). A nonsense mutation in CRYBB1 associated with autosomal dominant cataract linked to human chromosome 22q. American Journal of Human Genetics, 71, 1216\u20131221.",
    "McGowen, M. R., Tsagkogeorga, G., Williamson, J., Morin, P. A., & Rossiter, S. J. (2020). Positive selection and inactivation in the vision and hearing genes of cetaceans. Molecular Biology and Evolution, 37, 2069\u20132083.",
    "Meredith, R. W., Gatesy, J., Emerling, C. A., York, V. M., & Springer, M. S. (2013). Rod monochromacy and the coevolution of cetacean retinal opsins. PLoS Genetics, 9, e1003432.",
    "Michalakis, S., et al. (2006). Loss of CNGB1 protein leads to olfactory dysfunction and subciliary cyclic nucleotide-gated channel trapping. Journal of Biological Chemistry, 281, 35156\u201335166.",
    "Pras, E., et al. (2002). A missense mutation in the LIM2 gene is associated with autosomal recessive presenile cataract in an inbred Iraqi Jewish family. American Journal of Human Genetics, 70, 1363\u20131367.",
    "Ramachandran, R. D., et al. (2007). Autosomal recessive juvenile onset cataract associated with mutation in BFSP1. Human Genetics, 121, 475\u2013482.",
    "Reis, L. M., et al. (2013). Whole exome sequencing in dominant cataract identifies a new causative factor, CRYBA2, and a variety of novel alleles in known genes. Human Genetics, 132, 761\u2013770.",
    "RetNet, the Retinal Information Network. https://retnet.org/ (RRID:SCR_012733; accessed 11 December 2026)",
    "Riazuddin, S. A., et al. (2005). Mutations in \u03b2B3-crystallin associated with autosomal recessive cataract in two Pakistani families. Investigative Ophthalmology & Visual Science, 46, 2100\u20132106.",
    "Shiels, A., et al. (1998). A missense mutation in the human connexin50 gene (GJA8) underlies autosomal dominant \u2018zonular pulverulent\u2019 cataract, on chromosome 1q. American Journal of Human Genetics, 62, 526\u2013532.",
    "Shiels, A., Bennett, T. M., & Hejtmancik, J. F. (2010). Cat-Map: Putting cataract on the map. Molecular Vision, 16, 2007\u20132015.",
    "Shiels, A., & Hejtmancik, J. F. (2017). Mutations and mechanisms in congenital and age-related cataracts. Experimental Eye Research, 156, 95\u2013102.",
    "Springer, M. S., et al. (2016). Inactivation of cone-specific phototransduction genes in rod monochromatic cetaceans. Frontiers in Ecology and Evolution, 4, 61.",
    "Sun, H., et al. (2005). Gamma-S crystallin gene (CRYGS) mutation causes dominant progressive cortical cataract in humans. Journal of Medical Genetics, 42, 706\u2013710.",
    "Wen, Y., Sachs, G., & Athmann, C. (2000). A novel lens epithelium gene, LEP503, is highly conserved in different vertebrate species and is developmentally regulated in postnatal rat lens. Experimental Eye Research, 70, 159\u2013168.",
    "Wen, Y., Ibaraki, N., Reddy, V. N., & Sachs, G. (2001). Functional analysis of the promoter and chromosomal localization for human LEP503, a novel lens epithelium gene. Gene, 269, 61\u201371.",
    "Wistow, G., et al. (2005). \u03b3N-crystallin and the evolution of the \u03b2\u03b3-crystallin superfamily in vertebrates. FEBS Journal, 272, 2276\u20132291.",
    "Wyatt, K., et al. (2006). Lengsin is a survivor of an ancient family of class I glutamine synthetases re-engineered by evolution for a role in the vertebrate lens. Structure, 14, 1823\u20131834.",
    "Wyatt, K., et al. (2008). A role for lengsin, a recruited enzyme, in terminal differentiation in the vertebrate lens. Journal of Biological Chemistry, 283, 6607\u20136615.",
]
