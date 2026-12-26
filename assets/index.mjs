import * as library from './chem2line.js';

const Chem2Line = library.default || globalThis.Chem2Line;
export default Chem2Line;
export const {
    init, toSVG, analyze, functionalGroups, search, highlight, similarity,
    convert, toMolBlock, to3D, batch, renderInElement, observe
} = Chem2Line;
