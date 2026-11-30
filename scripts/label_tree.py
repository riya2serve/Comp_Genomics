"""
label_tree.py
Labels branches of the species tree for HyPhy RELAX.

    {Test}          every branch in the Psitt. clade, plus the stem branch that leads into it
    {Reference}     the non-parasitic species, plus any internal branch whose descendants are autotrophs
    (no label)      everything else - RELAX estimates these separately; don't affect test

Bootstrap values are removed becuase HyPhy might try to read them as node names.

Usage:
    python3 label_tree.py input.treefile output.nwk

"""
import sys

TEST_PREFIX = "Psittacanthus_"
REFERENCE = {"Vitis_vinifera", "Erythropalum_scandens","Scorodocarpus_borneensis"}


#---------------
# 1. Read the Newick strings
#    node = {"name": str, "length": str, "children": [nodes]}
#---------------

def parse_newick(text):
    text = text.strip().rstrip(";")
    pos = 0

    def parse_node():
        nonlocal pos
        node = {"name": "", "length": "", "children": []}
        if text[pos] == "(":
            pos += 1
            node["children"].append(parse_node())
            while text[pos] == ",":
                pos += 1
                node["children"].append(parse_node())
            pos += 1

        start = pos
        while pos < len(text) and text[pos] not in ":,()":
            pos += 1
        node["name"] = text[start:pos]
        #branch length
        if pos < len(text) and text[pos] == ":":
            pos += 1
            start = pos
            while pos < len(text) and text[pos] not in ",()":
                pos += 1
            node["length"] = text[start:pos]
        return node

    return parse_node()

def tips(node):
    """All tip names below this node."""
    if not node["children"]:
        return[node["name"]]
    return [t for child in node["children"] for t in tips(child)]

#---------------
# 2. Add labels
#---------------
def label(node, inside_test=False):
    below = tips(node)

    if not node["children"]:
        pass
    else:
        node["name"] = "" #dropping bootstrap value 


    is_test_clade = all(t.startswith(TEST_PREFIX) for t in below)
    is_reference = all(t in REFERENCE for t in below)

    if is_test_clade:
        node["name"] += "{Test}"
    elif is_reference:
        node["name"] += "{Reference}"


    for child in node["children"]:
        label(child)


def to_newick(node):
    text = ""
    if node["children"]:
        text = "(" + ",".join(to_newick(c) for c in node["children"]) + ")"
    text += node["name"]
    if node["length"]:
        text += ":" + node["length"]
    return text


#----------------
# 3. Main
#----------------
def main():
    tree = parse_newick(open(sys.argv[1]).read())
    label(tree)
    tree["name"] = ""
    newick = to_newick(tree) + ";"

    with open(sys.argv[2], "w") as f:
        f.write(newick + "\n")

    print(newick)
    print(f"\n{newick.count('{Test}')} Test branches,{newick.count('{Reference}')} Reference branches")



if __name__ == "__main__":
    main()

