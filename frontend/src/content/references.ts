export type Reference = {
  id: string;
  iso690: string;
};

export const REFERENCES: Reference[] = [
  {
    id: "ding2012",
    iso690:
      "DING, Jiandong; ZHOU, Shuigeng; GUAN, Jihong. Finding MicroRNA Targets in Plants: Current Status and Perspectives. Genomics, Proteomics & Bioinformatics, 2012, vol. 10, n.º 5, p. 264-275. DOI: 10.1016/j.gpb.2012.09.003.",
  },
  {
    id: "dai2011",
    iso690:
      "DAI, Xinbin; ZHUANG, Zhaohong; ZHAO, Patrick Xuechun. Computational analysis of miRNA targets in plants: current status and challenges. Briefings in Bioinformatics, 2011, vol. 12, n.º 2, p. 115-121. DOI: 10.1093/bib/bbq065.",
  },
  {
    id: "bologna2014",
    iso690:
      "BOLOGNA, Nicolas G.; VOINNET, Olivier. The Diversity, Biogenesis, and Activities of Endogenous Silencing Small RNAs in Arabidopsis. Annual Review of Plant Biology, 2014, vol. 65, p. 473-503. DOI: 10.1146/annurev-arplant-050213-035728.",
  },
  {
    id: "kozomara2019",
    iso690:
      "KOZOMARA, Ana; BIRGAOANU, Maria; GRIFFITHS-JONES, Sam. miRBase: from microRNA sequences to function. Nucleic Acids Research, 2019, vol. 47, n.º D1, p. D155-D162. DOI: 10.1093/nar/gky1141.",
  },
  {
    id: "guo2019",
    iso690:
      "GUO, Zhonglong, et al. PmiREN: a comprehensive encyclopedia of plant miRNAs. Nucleic Acids Research, 2020, vol. 48, n.º D1, p. D1114-D1121. DOI: 10.1093/nar/gkz894.",
  },
  {
    id: "martin2011",
    iso690:
      "MARTIN, Marcel. Cutadapt removes adapter sequences from high-throughput sequencing reads. EMBnet.journal, 2011, vol. 17, n.º 1, p. 10-12. DOI: 10.14806/ej.17.1.200.",
  },
];

export function cite(...ids: string[]): string {
  return ids
    .map((id) => {
      const index = REFERENCES.findIndex((item) => item.id === id);
      return index >= 0 ? `[${index + 1}]` : "";
    })
    .join("");
}
