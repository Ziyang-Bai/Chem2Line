const morganOptions = JSON.stringify({ radius: 2 });
const elements = (
    '* H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr ' +
    'Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu ' +
    'Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg ' +
    'Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og'
).split(' ');

const patterns = [
    ['羟基', '[CX4]-[OX2H1]'],
    ['酚羟基', 'c-[OX2H1]'],
    ['羧基', '[CX3;H1,$(C-[#6])](=[OX1])-[OX2H1]'],
    ['羧酸根', '[CX3;H1,$(C-[#6])](=[OX1])-[O-]'],
    ['酯基', '[CX3;H1,$(C-[#6])](=[OX1])-[OX2]-[#6;!$(C=[O,S,N])]'],
    ['酮羰基', '[#6]-[CX3](=[OX1])-[#6]'],
    ['醛基', '[CX3;H2,$([CH]-[#6])]=[OX1]'],
    ['醚键', '[#6;!$(C=[O,S,N])]-[OX2]-[#6;!$(C=[O,S,N])]'],
    ['胺基', '[NX3;+0;$(N-[#6]);!$(N-[!#6;!#1]);!$(N-C=[O,S,N])]'],
    ['酰胺基', '[CX3;H1,$(C-[#6])](=[OX1])-[NX3]'],
    ['硝基', '[#6]-[N+](=[OX1])-[O-]'],
    ['氰基', '[#6]-C#N'],
    ['巯基', '[#6;!$(C=O)]-[SX2H1]'],
    ['磺酸基', '[#6]-S(=O)(=O)-[OX2H1]'],
    ['磺酰胺基', '[#6]-S(=O)(=O)-[NX3]'],
    ['碳碳双键', 'C=C'],
    ['碳碳三键', 'C#C'],
    ['卤素', '[#6]-[F,Cl,Br,I]']
];

function formula(mol) {
    const { defaults, molecules } = JSON.parse(mol.get_json());
    const counts = {};
    let charge = 0;
    for (const atom of molecules[0].atoms) {
        const symbol = elements[atom.z ?? defaults.atom.z];
        counts[symbol] = (counts[symbol] || 0) + 1;
        if (atom.impHs) counts.H = (counts.H || 0) + atom.impHs;
        charge += atom.chg ?? defaults.atom.chg;
    }

    // Hill 顺序：含碳时先列 C、H，其余元素按符号排序。
    const symbols = Object.keys(counts).sort();
    let result = '';
    if (counts.C) {
        result = 'C' + (counts.C > 1 ? counts.C : '');
        if (counts.H) result += 'H' + (counts.H > 1 ? counts.H : '');
    }
    for (const symbol of symbols) {
        if (counts.C && (symbol === 'C' || symbol === 'H')) continue;
        result += symbol;
        if (counts[symbol] > 1) result += counts[symbol];
    }
    if (charge) result += charge > 0 ? '+' : '-';
    if (Math.abs(charge) > 1) result += Math.abs(charge);
    return result;
}

export function properties(mol) {
    return { descriptors: JSON.parse(mol.get_descriptors()), formula: formula(mol) };
}

export function search(rdkit, mol, smarts) {
    const pattern = typeof smarts === 'string' && smarts.trim();
    const query = pattern && !/\s/.test(pattern) && rdkit.get_qmol(pattern);
    if (!query) throw new SyntaxError('无效的 SMARTS: ' + smarts);
    try {
        const matches = JSON.parse(mol.get_substruct_matches(query));
        // RDKit 在没有匹配时返回 {}。
        return Array.isArray(matches) ? matches : [];
    } finally {
        query.delete();
    }
}

export function functionalGroups(rdkit, mol) {
    const groups = [];
    for (const [name, smarts] of patterns) {
        const matches = search(rdkit, mol, smarts);
        if (matches.length) groups.push({ name, smarts, matches });
    }
    return groups;
}

export function analyze(rdkit, mol) {
    const { CIP_atoms, CIP_bonds } = JSON.parse(mol.get_stereo_tags());
    return {
        ...properties(mol),
        fingerprint: mol.get_morgan_fp(morganOptions),
        stereo: {
            atoms: CIP_atoms.map(([atom, label]) => ({ atom, label: label.slice(1, -1) })),
            bonds: CIP_bonds.map(([a, b, label]) => ({ atoms: [a, b], label: label.slice(1, -1) }))
        },
        groups: functionalGroups(rdkit, mol)
    };
}

export function similarity(molA, molB) {
    const a = molA.get_morgan_fp(morganOptions);
    const b = molB.get_morgan_fp(morganOptions);
    let intersection = 0;
    let union = 0;
    for (let i = 0; i < a.length; i++) {
        if (a[i] === '1' || b[i] === '1') {
            union++;
            if (a[i] === b[i]) intersection++;
        }
    }
    return union ? intersection / union : 1;
}

export function convert(rdkit, mol, format) {
    if (format === 'smiles') return mol.get_smiles();
    if (format === 'molblock') return mol.get_molblock();
    if (format !== 'inchi' && format !== 'inchikey') throw new SyntaxError('不支持的转换格式: ' + format);
    const inchi = mol.get_inchi();
    if (!inchi) throw new Error('无法生成 InChI');
    if (format === 'inchi') return inchi;
    const key = rdkit.get_inchikey_for_inchi(inchi);
    if (!key) throw new Error('无法生成 InChIKey');
    return key;
}
