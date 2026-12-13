##09/05/2018
##@@author: Simon (Chong) Chu, DBMI, Harvard Medical School
##@@contact: chong.simon.chu@gmail.com

####Given gff3 annotation file, check whether a given site fall into some specific gene or not.
###By default, for GRCh37, use gencode.v28lift37.annotation.gff3, and for V38, use gencode.v28.GRCh38.annotation.gff3
###Note, different genes may start from the same location, thus when retrieve, it will return a list of hits.

####update on 01/27/2019: replace the query module from binary tree (with bug) to interval tree

import copy
import re

import global_values
from interval_index import GenomeIntervalIndex

# Every "gene_id=<value>" in a GFF3 line, the value cut where the attribute parser
# below would cut it (at ";", "=" or whitespace). Over a skipped line this yields a
# superset of the gene_id that line would have been parsed into.
_GENE_ID_RE = re.compile(r'gene_id=([^;=\s]*)')
_SKIPPED_BUF_LINES = 65536

class GFF3():
    def __init__(self, sf_gff3):
        self.sf_gff3=sf_gff3
        self.m_gene_annotation = {}
        self.m_region_info={}#key: gene_name. Value:
        self.b_with_chr = True
        self.m_interval_tree=None #GenomeIntervalIndex, built by index_gene_annotation_interval_tree

    # This indicates whether the chromosomes is in format "chr1" or "1"
    def set_with_chr(self, b_with_chr):
        self.b_with_chr = b_with_chr
####
    ## "self.b_with_chr" is the format gotten from the alignment file
    ## all other format should be changed to consistent with the "self.b_with_chr"
    def _process_chrm_name(self, chrm):
        b_chrm_with_chr = False
        if len(chrm) > 3 and chrm[:3] == "chr":  ##Here remove the "chr"
            b_chrm_with_chr = True

        # print chrm, self.b_with_chr, b_chrm_with_chr #################################################################

        if self.b_with_chr == True and b_chrm_with_chr == True:
            return chrm
        elif self.b_with_chr == True and b_chrm_with_chr == False:
            return "chr" + chrm
        elif self.b_with_chr == False and b_chrm_with_chr == True:
            return chrm[3:]
        else:
            return chrm

####
    def _process_chrm_name2(self, chrm):
        if len(chrm) > 3 and chrm[:3] == "chr":
            return chrm[3:]
        else:
            return chrm

    ####this version allow the start and end position extend some distance
    #each record in format:
    #chr17 HAVANA gene 7661779 7687550 . - . ID=ENSG00000141510.16;gene_id=ENSG00000141510.16;
    # level=2;tag=overlapping_locus;havana_gene=OTTHUMG00000162125.10
    #
    #s_chrms: optional set of chromosome names (as _process_chrm_name2 gives them, e.g. from
    #chrms_of_results). When given, only records on those chromosomes are parsed; the others
    #are skipped by their first column. Queries on those chromosomes return the same hits as
    #a full load, because the gene table is per chromosome and m_region_info is keyed by
    #gene_id: if any gene_id of a parsed record also occurs on a skipped line, the regions
    #would mix across chromosomes, so the whole file is loaded instead.
    #Returns True when every record was parsed (no s_chrms, or the fallback above), False
    #when only the records on s_chrms were. A load restricted to a set S answers queries on
    #any subset of S as a full load does, by the same argument.
    def load_gene_annotation_with_extnd(self, iextnd, s_chrms=None):
        if s_chrms is None:
            self._load_gene_annotation_with_extnd(iextnd, None)
            return True
        m_gene_annotation0 = copy.deepcopy(self.m_gene_annotation)
        m_region_info0 = copy.deepcopy(self.m_region_info)
        s_kept_ids, s_skipped_ids = self._load_gene_annotation_with_extnd(iextnd, s_chrms)
        if s_kept_ids.isdisjoint(s_skipped_ids):
            return False
        self.m_gene_annotation = m_gene_annotation0
        self.m_region_info = m_region_info0
        self._load_gene_annotation_with_extnd(iextnd, None)
        return True

    #With s_chrms None, parses every record and returns None. Otherwise parses only the
    #records on s_chrms and returns (gene_ids of the parsed records, a superset of the
    #gene_ids of the skipped lines). "" stands in the second set whenever a line was skipped.
    def _load_gene_annotation_with_extnd(self, iextnd, s_chrms):
        s_kept_ids = set()
        s_skipped_ids = set()
        m_keep = {}
        l_skipped = []
        with open(self.sf_gff3) as fin_gene:
            for line in fin_gene:
                if len(line.rstrip())<1:
                    continue
                fields = line.split()
                if s_chrms is not None:
                    b_keep = m_keep.get(fields[0])
                    if b_keep is None:
                        b_keep = self._process_chrm_name2(fields[0]) in s_chrms
                        m_keep[fields[0]] = b_keep
                    if b_keep == False:
                        l_skipped.append(line)
                        if len(l_skipped) >= _SKIPPED_BUF_LINES:
                            s_skipped_ids.update(_GENE_ID_RE.findall("".join(l_skipped)))
                            s_skipped_ids.add("")
                            l_skipped = []
                        continue

                if len(fields)<9:
                    continue
                if fields[0][0]=="#":
                    continue

                tmp_chrm = fields[0]
                chrm = self._process_chrm_name2(tmp_chrm)
                ori_start_pos=int(fields[3])
                ori_end_pos=int(fields[4])
                start_pos = ori_start_pos - iextnd
                end_pos = ori_end_pos + iextnd

                region_type=fields[2]#gene, transcript, exon, UTR5, UTR3, downstream, upstream ...
                if region_type=="transcript":#skip transcript
                    continue
                b_rc = False
                if fields[6] == "-":
                    b_rc = True

                sinfo=fields[8]
                sinfo_fields=sinfo.split(";")
                gene_id=""
                gene_type=""
                region_id=""
                gene_name=""
                for tmp_field in sinfo_fields:
                    tt_fields=tmp_field.split("=")
                    if tt_fields[0] == "ID":
                        region_id=tt_fields[1]
                    if tt_fields[0]=="gene_id":
                        gene_id=tt_fields[1]
                    if tt_fields[0]=="gene_type":
                        gene_type=tt_fields[1]
                    if tt_fields[0] == "gene_name":
                        gene_name=tt_fields[1]
                if s_chrms is not None:
                    s_kept_ids.add(gene_id)

                if region_type=="gene":
                    ####save the gene information
                    if chrm not in self.m_gene_annotation:
                        self.m_gene_annotation[chrm] = {}
                    if start_pos in self.m_gene_annotation[chrm]:
                        ##Here change the start position a little bit, as sometimes some genes have same start position
                        start_pos=start_pos-1
                        while start_pos in self.m_gene_annotation[chrm]:
                            start_pos = start_pos - 1
                        #print "Position {0}:{1} has more than  1 annotation, change a little bit!".format(chrm, start_pos)

                    extd_start_pos = start_pos  ###here extend the left boundary a little bit
                    if extd_start_pos not in self.m_gene_annotation[chrm]:
                        self.m_gene_annotation[chrm][extd_start_pos] = []
                    self.m_gene_annotation[chrm][extd_start_pos].append((end_pos, b_rc, gene_id, gene_type, gene_name)) #
                    ####Also save to the region dictionary
                    self.m_region_info[gene_id]={}#here we create two types of region: upstream_1k, downstream_1k
                    s_up_id=global_values.UP_STREAM_REGION+":"+gene_id
                    self.m_region_info[gene_id][s_up_id]=(start_pos, ori_start_pos)
                    s_down_id=global_values.DOWN_STREAM_REGION+":"+gene_id
                    self.m_region_info[gene_id][s_down_id] = (ori_end_pos, end_pos)
                else:
                    if gene_id not in self.m_region_info:
                        self.m_region_info[gene_id]={}
                    self.m_region_info[gene_id][region_id]=(ori_start_pos, ori_end_pos)
        if s_chrms is None:
            return None
        if len(l_skipped) > 0:
            s_skipped_ids.update(_GENE_ID_RE.findall("".join(l_skipped)))
            s_skipped_ids.add("")
        return s_kept_ids, s_skipped_ids

    #The chromosome names annotate_results will look up for sf_ori_rslt (column 1 of every
    #line not starting with "#"), in both forms get_gene_id_type and query_by_position use.
    def chrms_of_results(self, sf_ori_rslt):
        s_chrms = set()
        with open(sf_ori_rslt) as fin_rslt:
            for line in fin_rslt:
                if line[0] == "#":
                    continue
                fields = line.split(None, 1)
                if len(fields) < 1:
                    continue
                s_chrms.update(self.chrm_forms(fields[0]))
        return s_chrms

    #The names chrms_of_results gives for one chromosome name.
    def chrm_forms(self, chrm0):
        chrm = self._process_chrm_name2(chrm0)
        return (chrm, self._process_chrm_name2(chrm))
####

    # ##For each chrom, sort according to the start position of each region
    # def index_gene_annotation(self):
    #     for chrm in self.m_gene_annotation:
    #         for pos in self.m_gene_annotation[chrm]:
###########################
        #print self.m_gene_chrm_regions
#
    def index_gene_annotation_interval_tree(self):
        index=GenomeIntervalIndex()
        for chrm in self.m_gene_annotation:
            m_pos=self.m_gene_annotation[chrm]
            starts=list(m_pos.keys())
            ends=[m_pos[start_pos][0][0] for start_pos in starts]
            index.set_chrom(chrm, starts, ends)
        self.m_interval_tree = index

    # For a given position, check whether it falls in a region
    # If hit, then return "True, chrm, start_pos_of_region "
    ##This is implemented by binary search
    #this version has a bug when try to check up and down
    #will not bu used anymore
    ##Search gene annotation
    # def find_hit_genes(self, chrm1, pos):
    #
    #     if chrm not in self.m_gene_chrm_regions:
    #
    #     while lo <= hi:
    #         if pos >= mid_start_pos and pos <= mid_end_pos:
    #             #find one hit
    #         elif pos > mid_start_pos:
    #         else:
    #
    #     if idx_hit==-1:
    #     else:
    #         while idx_hit>=0:#check those up the idx
    #             if pos >= mid_start_pos and pos <= mid_end_pos:
    #             else:
    #
    #         while idx_hit<n_all:
    #             if pos >= mid_start_pos and pos <= mid_end_pos:
    #             else:

    #
    ####B8b FIXED (2026-07-25): this used to append hits in SET-iteration order. When a position
    ####overlaps several genes, get_gene_id_type preserves that order into l_rslt and
    ####annotate_results joins them with "/", so the VCF GENE_INFO field could read
    ####"intron:A/intron:B" or "intron:B/intron:A" arbitrarily between runs. It does not move
    ####calls (VCF columns 1-8 are unaffected), so the downstream gate cannot see it -- but it is
    ####a real reproducibility wart in a user-facing annotation.
    ####Hits now come back ascending by gene start position. See §4 B8b.
    def query_by_position(self, chrm1, pos):
        if self.m_interval_tree is None:
            return []
        chrm = self._process_chrm_name2(chrm1)
        return self.m_interval_tree.hit_starts(chrm, pos)

    #find the gene-id and gene-type if the given position hit a gene
    def get_gene_id_type(self, chrm1, pos):
        chrm = self._process_chrm_name2(chrm1)

        l_rslt=[]
        l_hits=self.query_by_position(chrm, pos)
        if len(l_hits)>0:
            for gene_istart in l_hits:
                s_region_type = "intron"
                s_id=self.m_gene_annotation[chrm][gene_istart][0][2]
                s_type=self.m_gene_annotation[chrm][gene_istart][0][3]
                s_name=self.m_gene_annotation[chrm][gene_istart][0][4]
                for region_type in self.m_region_info[s_id]:
                    istart=self.m_region_info[s_id][region_type][0]
                    iend=self.m_region_info[s_id][region_type][1]
                    if pos>=istart and pos<=iend:
                        s_region_type=region_type+":"+s_name
                if s_region_type=="intron":
                    s_region_type="intron:"+s_id+":"+s_name
                l_rslt.append((s_id, s_type, s_region_type))

        return l_rslt
####
####
    #suppose the input in format: chrm pos ....
    def annotate_results(self, sf_ori_rslt, sf_out):
        with open(sf_ori_rslt) as fin_rslt, open(sf_out, "w") as fout_rslt:
            for line in fin_rslt:
                if line[0]=="#":
                    s_info=line.rstrip()
                    s_info+="\tgene_info\n"
                    fout_rslt.write(s_info)
                    continue
                fields=line.split()
                chrm=fields[0]
                pos=int(fields[1])

                l_hits=self.get_gene_id_type(chrm, pos)
                s_hit_genes=""
                for rcd in l_hits:
                    if s_hit_genes != "":
                        s_hit_genes += "/"
                    s_rcd=rcd[2]
                    s_hit_genes+=s_rcd
                if s_hit_genes=="":
                    s_hit_genes=global_values.NON_GENE

                s_info=line.rstrip()
                s_info+=("\t"+s_hit_genes+"\n")
                fout_rslt.write(s_info)
####