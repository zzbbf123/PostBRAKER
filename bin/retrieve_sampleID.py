#!/usr/bin/env python3

# update: 20261028
# Retrieve the sample ID based on the prefix of the gene name.
# author : zhoubiaofeng

import sys
import re
from collections import defaultdict

class preDeal:
    def __init__(self, excludelist=False, specieslistfile = "list"):
        if excludelist: self.excludelist = [ line.strip() for line in open(excludelist, 'r').readlines() ]
        else: self.excludelist = []
        self.specieslistfile = specieslistfile

    def parseList(self):
        ''' format: species_name, prefix of gene id, use uppercase of gene id 1 true / 0 or absent false, could be regex
            Qsub Qsub 1
            Ccha Ccha 1
            SDTS SDTS*ag 0
        '''
        coordict = defaultdict() # format: {regex : samplename}
        #revcoordict = defaultdict() # format: {samplename : regex}
        coordlist = []           # format : regex list
        samples = []             # format : sample list

        for line in open(self.specieslistfile, 'r').readlines():
            ele = re.split('[\t ]',line.strip())
            if ele[0] not in self.excludelist: samples.append(ele[0])
            else: continue

            if len(ele) > 2:
                # use information in third colnum
                if ele[2] == "1":
                    coordict[ele[1].upper()+"(?:UN)?[0-9]{0,4}G"] = ele[0]
                    coordlist.append(ele[1].upper()+"(?:UN)?[0-9]{0,4}G") # only for my data, use regular expression and upper PREFIX

                elif ele[2] == "2":
                    coordict[ele[1]+"(?:UN)?[0-9]{0,4}G"] = ele[0]
                    coordlist.append(ele[1]+"(?:UN)?[0-9]{0,4}G")         # only for my data, use regular expression and custom defined PREFIX 

                else:                                                     # unknown type, use custom regex
                    coordict[ele[1]] = ele[0]
                    coordlist.append(ele[1])

            else: # default setting 
                coordict[ele[1]] = ele[0]
                coordlist.append(ele[1])
        print(coordlist, file=sys.stderr)
        for i in range(len(coordlist)):
            if i == len(coordlist): break
            for i2 in range(i+1, len(coordlist)):
                #assert not coordlist[i].startswith(coordlist[i2]) and not coordlist[i2].startswith(coordlist[i]), f'bad coords id f{coordlist[i]} and f{coordlist[i2]}'
                assert not re.match( f'^{coordlist[i]}', coordlist[i2]) and not re.match( f'^{coordlist[i2]}', coordlist[i]), \
                       f'bad coords id f{coordlist[i]} and f{coordlist[i2]}'
        return samples, coordict, coordlist

        '''
        usage:
        from retrieve_sampleID import preDeal

        species_list = 'list'
        deal = preDeal(specieslistfile = species_list)
        samples, coordict, coordlist = deal.parseList()

        def get_sample(gene_id, coordict):
            for pattern, sample in coordict.items():
                if re.fullmatch(pattern, gene_id):
                    return sample
            return None
        '''
