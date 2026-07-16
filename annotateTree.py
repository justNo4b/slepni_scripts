import argparse
import os
from Bio import SeqIO
from Bio import Entrez
from Bio import Phylo


def _getMode(argument):
    if (argument == "pr" or argument == "nt"):
        return argument
    return "pr"


def _filterBootstrap(bootstrapFilterPercent, bootstrapMax):
    # iterate all nonterminal nodes
    nonTerminal = tree.find_clades(terminal=False)
    while True:
        clade = next(nonTerminal, False)
        if (not clade): break
        c = clade.confidence
        if ((c != None) and (c * 100 / bootstrapMax) < bootstrapFilterPercent):
            clade.confidence = 0
        if ((c != None) and (c * 100 / bootstrapMax) >= bootstrapFilterPercent):
            clade.confidence = bootstrapMax
    return

def _filterBootstrapManual():
    global outFile
    # ask user for a Bootstraps params performed
    print("-------------------------------------------------------")
    print("Removing unreliable bootstraps:")
    print("-------------------------------------------------------")
    print("Max bootstraps performed:")
    bootstrapMax = int(input())
    print("Remove less than (%):")
    filterpercent = input()
    bootstrapFilterPercent = int(filterpercent)
    _filterBootstrap(bootstrapFilterPercent, bootstrapMax)
    outFile =  "fb" + filterpercent + "_" + outFile
    return


def _filterUFBootstrap():
    ## From https://iqtree.github.io/doc/Frequently-Asked-Questions#how-do-i-interpret-ultrafast-bootstrap-ufboot-support-values
    ## UFBoot support values are more unbiased: 95% support correspond roughly to a probability of 95% that a clade is true. 
    ## So this has a different meaning than the normal (more conservative) bootstrap supports. 
    ## For UFBoot, you should only start to rely on a branch if its support is >= 95%. 
    _filterBootstrap(95, 100)
    return


def _formatName(id, name, strain):
    s = "[" + id +"] " + name + " " + strain
    return s

def _getcountry(geo_loc_string):
    if (":" in geo_loc_string):
        return geo_loc_string.split(":")[0]
    
    return geo_loc_string

def _getloc(geo_loc_string):
    if (":" in geo_loc_string):
        return geo_loc_string.split(":")[1]
    return " "
    

def _constructMetadata(name, strain, isolate, country, loca, host):
    s = ""
    s += name + "\t"
    s += strain + "\t"
    s += isolate + "\t"
    s += country + "\t"
    s += loca + "\t"
    s += host + "\n"

    return s

#################
# Step 0. Grap command line parameters
#
parser = argparse.ArgumentParser()
parser.add_argument("-i", "--file_input", type=str, help="Input file.")
parser.add_argument("-o", "--file_output", type=str, help="Output file")
parser.add_argument("-m", "--mode", type=str, help="MODE, nt for nucleotide sequences, pr for protein, pr by default", default="pr")
parser.add_argument("-geo", "--geo_loc", action="store_true", help="Fetch Geo Loc name from entry (if avaliable)")
parser.add_argument("-strain", "--get_strain", action="store_true", help="Fetch strain or isolate name (if avaliable)")
parser.add_argument("-e", "--email", type=str, help="Email, required to access NCBI via Enterez")
parser.add_argument("-fb", "--filter_bootstrap", action="store_true", help="Set bootstraps lower than certain percent value to zero")
parser.add_argument("-ufb", "--filter_ultra_fast_bootstrap", action="store_true", help="Set unreliable UFbootstraps values to zero")
parser.add_argument("-st", "--save_temp", action="store_true", help="Use this option in order to save temp file")
parser.add_argument("-si", "--save_additional_info", action="store_true", help="Use this option to save additional info as a metadata file for Figtree")

file        = parser.parse_args().file_input
outFile     = parser.parse_args().file_output
filterBoot  = parser.parse_args().filter_bootstrap
email       = parser.parse_args().email
saveTemp    = parser.parse_args().save_temp
saveInfo    = parser.parse_args().save_additional_info
geoLoc      = parser.parse_args().geo_loc
getStrain   = parser.parse_args().get_strain
filterUFBoot= parser.parse_args().filter_ultra_fast_bootstrap
mode        = _getMode(parser.parse_args().mode)




Entrez.email = email
fetchNum = ""
tempFile = "temp.gb"
addInfo  = []
addInfo.append("taxa\tstrain\tisolate\tcountry\tlocation\thost\n")


####################################
#
#   Step 1. Read input file (phylogenetic tree)
#   Get all IDs
#
#   use get_terminals() to get all terminal nodes as a list it seems (usefull for getting names)
#
#   use get_nonterminals() to get all internal nodes (NOTE: also root)


tree = Phylo.read(file, "newick")
terminals = tree.get_terminals()
for entry in terminals:
    fetchNum = fetchNum + entry.name + ","

#######################################
#
#   efetch - ids must be separated by ','
#
#  To get full record
#  for nucleotide use: rettype="gb", retmode="text"
#  for protein use:    rettype="gp", retmode="text"
# NOTE: for some reason nucleotide queries more sensitive to wrong-formatted IDs
# will need some fixes for later filtering
#
#   Step 2. Get full information from GenBank in requested gb format
if (mode == "nt"):
    handle = Entrez.efetch(db="nucleotide", id=fetchNum, rettype="gb", retmode="text")
else:
    handle = Entrez.efetch(db="protein", id=fetchNum, rettype="gp", retmode="text")

with open(tempFile, "w") as output:
    output.write(handle.read())



###########################################
#   Step 3: Annotate the tree names
#
#   smh record.annotations["organism"] sometimes produce additional
#   higher taxon shit, thus use features -> qualifiers
with open(tempFile) as temp:
    for record in SeqIO.parse(temp, "gb"):
        ## Id can contain version in GB file (ie. ON137711.1, while not having it in the tree)
        try:
            clade = next(tree.find_clades(name=record.id))
        except StopIteration:
            ## Try with trimmed name
            try:
                trimedname = record.id.split(".")[0]
                clade = next(tree.find_clades(name=trimedname))
            except StopIteration:
                print("Problem with clade: " + record.id + " continuing without it... ")
            
        add = ""
        strain = ""
        isolate = ""
        country = ""
        location = ""
        host = ""
        if (("strain" in record.features[0].qualifiers)):
            strain = record.features[0].qualifiers["strain"][0]
            if (getStrain):
                add += strain
        elif (("isolate" in record.features[0].qualifiers)):
            isolate = record.features[0].qualifiers["isolate"][0]
            if (getStrain and strain == ""): add += isolate

        if (("geo_loc_name" in record.features[0].qualifiers)):
            country =  _getcountry(record.features[0].qualifiers["geo_loc_name"][0])
            location = _getloc(record.features[0].qualifiers["geo_loc_name"][0])
            if (geoLoc): add += record.features[0].qualifiers["geo_loc_name"][0]

        if (("host" in record.features[0].qualifiers)):
            host = record.features[0].qualifiers["host"][0]

        clade.name = _formatName(record.id, record.features[0].qualifiers["organism"][0], add)
        if (saveInfo): addInfo.append(_constructMetadata(clade.name, strain, isolate, country, location, host))




###########################################
#   Step 4: Remove bootstraps if they are lower than
#           certain percentage
#

if (filterBoot): 
    _filterBootstrapManual()
elif(filterUFBoot):
    _filterUFBootstrap()



###########################################
#   Step 4: Save it in a proper format
#
Phylo.write(tree, outFile, "newick")

###########################################
#   Step 5: Write additional info
#
if (saveInfo):
    with open(outFile+"_info.txt", "w") as output:
        for record in addInfo:
                output.writelines(record)
    output.close()

###########################################
#   Step 6: Remove temp garbage
#
if (not saveTemp): os.remove(tempFile)
