#! /usr/bin/bash
# remove empty directories under the output tree

find /home/yuan/omics/output/pdb/combo5 -type d -empty -print -exec rm -d {} +
