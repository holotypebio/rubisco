"""
Tests for the backbone constraints: members are 1, others in scope 0, tips outside scope free, a
tip lacking the members' rank under their parent free, an excluded member genus on the other
side, a genus named in a row placed despite lacking a rank, free genera and tips free (and stale
free entries reported), a split with
nothing to split dropped (pilot subsamples), and the IQ-TREE -g constraint tree nesting clades.
"""

import build_constraints as bc


class FakeTaxonomy:
    """Panicoideae > {Paniceae > {Melinidinae, Cenchrinae, (no subtribe)}, Paspaleae}; Pooideae."""

    def __init__(self):
        self.parent = {"1": "0", "2": "1", "3": "2", "4": "2", "5": "1", "6": "0",
                       "10": "3", "11": "4", "12": "2", "13": "5", "14": "6"}
        self.rank = {"0": "family", "1": "subfamily", "2": "tribe", "3": "subtribe",
                     "4": "subtribe", "5": "tribe", "6": "subfamily",
                     "10": "genus", "11": "genus", "12": "genus", "13": "genus", "14": "genus"}
        self.name = {"0": "Poaceae", "1": "Panicoideae", "2": "Paniceae", "3": "Melinidinae",
                     "4": "Cenchrinae", "5": "Paspaleae", "6": "Pooideae", "10": "Urochloa",
                     "11": "Setaria", "12": "Sacciolepis", "13": "Paspalum", "14": "Poa"}

    def lookup(self, text, classes, rank=None):
        return [(t, "scientific name") for t, n in self.name.items() if n == text]

    def resolve_id(self, taxid):
        return taxid if taxid in self.parent else ""

    def lineage(self, taxid):
        out = []
        while taxid in self.parent:
            out.append(taxid)
            taxid = self.parent[taxid]
        return out + [taxid]


TIPS = {"uro1": ("10", "Urochloa"), "uro2": ("10", "Urochloa"), "set1": ("11", "Setaria"),
        "set2": ("11", "Setaria"), "sac1": ("12", "Sacciolepis"), "pas1": ("13", "Paspalum"),
        "pas2": ("13", "Paspalum"), "poa1": ("14", "Poa")}


def rows(*specs):
    return [{"split": s, "scope": scope, "members": members, "source": "x", "note": ""}
            for s, scope, members in specs]


def test_members_others_and_out_of_scope():
    aln, counts, _ = bc.build(rows(("paniceae", "Panicoideae", "Paniceae")), TIPS, FakeTaxonomy(),
                           set())
    assert aln["uro1"] == "1" and aln["sac1"] == "1" and aln["pas1"] == "0"
    assert "poa1" not in aln                      # outside every scope: left free entirely
    assert counts["paniceae"]["1"] == 5 and counts["paniceae"]["0"] == 2


def test_tip_without_the_members_rank_is_free():
    aln, _, _ = bc.build(rows(("melinidinae", "Paniceae", "Melinidinae")), TIPS, FakeTaxonomy(),
                      set())
    assert aln["uro1"] == "1" and aln["set1"] == "0"
    assert "sac1" not in aln                       # a Paniceae genus with no subtribe: all free
    assert "pas1" not in aln                       # outside the split's scope


def test_excluded_member_genus_is_on_the_other_side():
    aln, counts, _ = bc.build(rows(("paniceae", "Panicoideae", "Paniceae;-Setaria")), TIPS,
                              FakeTaxonomy(), set())
    assert aln["uro1"] == "1" and aln["set1"] == "0" and aln["pas1"] == "0"
    assert counts["paniceae"]["1"] == 3 and counts["paniceae"]["0"] == 4


def test_a_named_genus_is_placed_although_it_lacks_a_subtribe():
    # Sacciolepis has no subtribe: free in the melinidinae split until another row names it
    aln, _, tree = bc.build(rows(("melinidinae", "Paniceae", "Melinidinae"),
                                 ("cenchrinae_sac", "Paniceae", "Cenchrinae;Sacciolepis")),
                            TIPS, FakeTaxonomy(), set())
    assert aln["sac1"] == "01"
    assert tree == "((sac1,set1,set2),(uro1,uro2));"


def test_free_genera_and_tips():
    aln, counts, _ = bc.build(rows(("paniceae", "Poaceae", "Paniceae")), TIPS, FakeTaxonomy(),
                           {"Setaria", "pas2"})
    assert "set1" not in aln and "pas2" not in aln
    assert aln["uro1"] == "1" and aln["pas1"] == "0" and aln["poa1"] == "0"
    assert counts["paniceae"]["-"] == 3


def test_free_entries_matching_nothing_are_reported():
    assert bc.unmatched_free({"Setaria", "pas2", "OLD.1_cds2", "Zea"}, TIPS) == ["OLD.1_cds2", "Zea"]


def test_split_with_nothing_to_split_is_dropped():
    aln, counts, _ = bc.build(rows(("paniceae", "Poaceae", "Paniceae"),
                                ("paspaleae", "Panicoideae", "Paspaleae")),
                           {k: v for k, v in TIPS.items() if k != "pas2"}, FakeTaxonomy(), set())
    assert counts["paniceae"]["used"] and not counts["paspaleae"]["used"]
    assert len(aln["uro1"]) == 1


def test_constraint_tree_nests_clades_and_drops_partly_free_tips():
    _, _, tree = bc.build(rows(("paniceae", "Panicoideae", "Paniceae"),
                               ("melinidinae", "Paniceae", "Melinidinae")), TIPS, FakeTaxonomy(),
                          set())
    # sac1 has no subtribe (free inside Paniceae for the subtribe split): left out entirely
    assert tree == "(((uro1,uro2),set1,set2),pas1,pas2);"


def test_no_usable_split_gives_an_empty_constraint_tree():
    _, counts, tree = bc.build(rows(("paspaleae", "Panicoideae", "Paspaleae")),
                               {k: v for k, v in TIPS.items() if k != "pas2"}, FakeTaxonomy(), set())
    assert not counts["paspaleae"]["used"] and tree == ""
