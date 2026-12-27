"""Small generated fixtures. No downloads, model weights or database required."""

import os

import pytest

from cadd_structure.preparation.runtime import Output


@pytest.fixture
def meeko_worker():
    if not os.environ.get("CADD_STRUCTURE_MEEKO_PYTHON"):
        from importlib.util import find_spec

        if find_spec("meeko") is None:
            pytest.skip("Set CADD_STRUCTURE_MEEKO_PYTHON or install the optional meeko extra")


def atom(
    i, name, component, number, xyz, element, *, chain="A", alt="", ins="", occ=1, b=16, het=False
):
    label = name if len(name) == 4 or len(element) > 1 else " " + name
    return (
        f"{'HETATM' if het else 'ATOM':6}{i:5} {label:4}{alt:1}{component:>3} {chain}{number:4}{ins:1}   "
        + "".join(f"{v:8.3f}" for v in xyz)
        + f"{occ:6.2f}{b:6.2f}          {element:>2}"
    )


@pytest.fixture
def pdb(tmp_path):
    path = tmp_path / "fragment.pdb"
    path.write_text(
        "\n".join(
            [
                atom(1, "N", "GLY", 21, (0, 0, 0), "N"),
                atom(2, "CA", "GLY", 21, (1.45, 0, 0), "C"),
                atom(3, "C", "GLY", 21, (2, 1.43, 0), "C"),
                atom(4, "O", "GLY", 21, (1.45, 2.42, 0), "O"),
                atom(5, "N", "ALA", 22, (3.3, 1.45, 0), "N", ins="B"),
                atom(6, "CA", "ALA", 22, (4, 2.7, 0), "C", ins="B"),
                atom(7, "CB", "ALA", 22, (5.5, 2.52, 0), "C", ins="B"),
                atom(8, "C", "ALA", 22, (3.58, 3.54, 1.23), "C", ins="B"),
                atom(9, "O", "ALA", 22, (4.45, 4.1, 1.9), "O", ins="B"),
                "TER",
                atom(10, "ZN", "ZN", 150, (19, 0, 0), "Zn", het=True),
                atom(11, "O", "HOH", 201, (1.45, 5.25, 0), "O", occ=0.7, b=19, het=True),
                atom(12, "O", "HOH", 202, (1.45, 8.16, 0), "O", het=True),
                atom(13, "O", "HOH", 203, (21.1, 0, 0), "O", het=True),
                atom(14, "O", "HOH", 204, (35, 0, 0), "O", het=True),
                "CONECT   10   13",
                "END",
                "",
            ]
        )
    )
    return path


@pytest.fixture
def cif(tmp_path):
    path = tmp_path / "experiment.cif"
    path.write_text("""data_1XAA
_entry.id 1XAA
_exptl.method 'X-RAY DIFFRACTION'
loop_
_entity.id
_entity.type
1 polymer
2 water
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_seq_one_letter_code_can
1 'polypeptide(L)' G
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 GLY
loop_
_struct_asym.id
_struct_asym.entity_id
P 1
W 2
loop_
_pdbx_struct_assembly.id
_pdbx_struct_assembly.details
_pdbx_struct_assembly.method_details
_pdbx_struct_assembly.oligomeric_details
_pdbx_struct_assembly.oligomeric_count
1 author_defined_assembly ? dimeric 2
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 '(1,2)' P,W
loop_
_pdbx_struct_oper_list.id
_pdbx_struct_oper_list.type
_pdbx_struct_oper_list.matrix[1][1]
_pdbx_struct_oper_list.matrix[1][2]
_pdbx_struct_oper_list.matrix[1][3]
_pdbx_struct_oper_list.vector[1]
_pdbx_struct_oper_list.matrix[2][1]
_pdbx_struct_oper_list.matrix[2][2]
_pdbx_struct_oper_list.matrix[2][3]
_pdbx_struct_oper_list.vector[2]
_pdbx_struct_oper_list.matrix[3][1]
_pdbx_struct_oper_list.matrix[3][2]
_pdbx_struct_oper_list.matrix[3][3]
_pdbx_struct_oper_list.vector[3]
1 'identity operation' 1 0 0 0 0 1 0 0 0 0 1 0
2 'crystal symmetry operation' -1 0 0 40 0 -1 0 0 0 0 1 0
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 100 N N . GLY P 1 1 A 1.123456 2 3 1 14 72 GLY AB N 1
ATOM 102 C CA . GLY P 1 1 A 2.5 2 3 1 15 72 GLY AB CA 1
ATOM 105 C C . GLY P 1 1 A 3.1 3.4 3 1 15 72 GLY AB C 1
ATOM 109 O O . GLY P 1 1 A 2.7 4.5 3 1 15 72 GLY AB O 1
HETATM 110 O O . HOH W 2 . ? 2.7 7.2 3 0.82 18 102 HOH AB O 1
""")
    return path


@pytest.fixture
def execute(tmp_path):
    def run(workflow, config):
        root = tmp_path / workflow.tool_name
        index = 0
        while root.exists():
            index += 1
            root = tmp_path / f"{workflow.tool_name}-{index}"
        root.mkdir()
        out = Output(root)
        workflow(config).execute(config, out)
        return out

    return run
