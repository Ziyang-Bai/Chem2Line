import { ConformerGenerator, ForceFieldMMFF94, Molecule, Resources } from './openchemlib/openchemlib.js';

const resources = import.meta.url.startsWith('file:')
    ? Resources.registerFromNodejs()
    : Resources.registerFromUrl();

export async function generate(smiles) {
    await resources;
    if (!smiles.trim()) throw new SyntaxError('请输入 SMILES');
    const mol = Molecule.fromSmiles(smiles);
    const generator = new ConformerGenerator(42);
    if (!generator.getOneConformerAsMolecule(mol)) throw new Error('无法生成 3D 构象');

    // MMFF94 只覆盖部分原子类型，其余分子仍可显示初始构象。
    let optimized = false;
    try {
        const field = new ForceFieldMMFF94(mol, ForceFieldMMFF94.MMFF94);
        optimized = field.minimise() === 0;
    } catch (error) {
        console.warn('MMFF94 优化失败', error);
    }

    mol.ensureHelperArrays(Molecule.cHelperRings);
    mol.center();
    const atoms = [];
    for (let i = 0; i < mol.getAllAtoms(); i++) {
        const { x, y, z } = mol.getCoordinates(i);
        if (![x, y, z].every(Number.isFinite)) throw new Error('3D 坐标无效');
        atoms.push({ symbol: mol.getAtomLabel(i), x, y, z });
    }
    const bonds = [];
    for (let i = 0; i < mol.getAllBonds(); i++) {
        bonds.push({
            start: mol.getBondAtom(0, i), end: mol.getBondAtom(1, i),
            type: mol.getBondOrder(i), aromatic: mol.isAromaticBond(i)
        });
    }
    return { smiles, atoms, bonds, optimized };
}
