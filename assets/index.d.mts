export interface DrawingOptions {
    width?: number;
    height?: number;
    legend?: string;
    legendFontSize?: number;
    bondLineWidth?: number;
    addAtomIndices?: boolean;
    addBondIndices?: boolean;
    addStereoAnnotation?: boolean;
    explicitMethyl?: boolean;
    atoms?: number[];
    bonds?: number[];
    [key: string]: unknown;
}

export interface RenderOptions extends DrawingOptions {
    left?: string;
    right?: string;
}

export interface Match {
    atoms: number[];
    bonds: number[];
}

export interface FunctionalGroup {
    name: string;
    smarts: string;
    matches: Match[];
}

export interface Depiction {
    smiles: string;
    svg: string;
    formula: string;
    descriptors: Record<string, number>;
}

export interface Analysis extends Depiction {
    fingerprint: string;
    groups: FunctionalGroup[];
    stereo: {
        atoms: { atom: number; label: string }[];
        bonds: { atoms: [number, number]; label: string }[];
    };
}

export interface Model {
    smiles: string;
    atoms: { symbol: string; x: number; y: number; z: number }[];
    bonds: { start: number; end: number; type: number; aromatic: boolean }[];
    optimized: boolean;
}

export type Format = 'smiles' | 'molblock' | 'inchi' | 'inchikey';
export type BatchResult = ({ input: string } & Depiction) | { input: string; error: string };

export function init(options?: { wasmBinary?: ArrayBuffer | Uint8Array }): Promise<{ version(): string }>;
export function toSVG(input: string, options?: DrawingOptions): Promise<string>;
export function analyze(input: string, options?: DrawingOptions): Promise<Analysis>;
export function functionalGroups(input: string): Promise<FunctionalGroup[]>;
export function search(input: string, smarts: string): Promise<Match[]>;
export function highlight(input: string, smarts: string, options?: DrawingOptions): Promise<string>;
export function similarity(input: string, other: string): Promise<number>;
export function convert(input: string, format: Format): Promise<string>;
export function toMolBlock(input: string): Promise<string>;
export function to3D(smiles: string): Promise<Model>;
export function batch(inputs: readonly string[], options?: DrawingOptions): Promise<BatchResult[]>;
export function renderInElement(root?: Node, options?: RenderOptions): Promise<number>;
export function observe(root?: Node, options?: RenderOptions): MutationObserver;

declare const Chem2Line: {
    init: typeof init;
    toSVG: typeof toSVG;
    analyze: typeof analyze;
    functionalGroups: typeof functionalGroups;
    search: typeof search;
    highlight: typeof highlight;
    similarity: typeof similarity;
    convert: typeof convert;
    toMolBlock: typeof toMolBlock;
    to3D: typeof to3D;
    batch: typeof batch;
    renderInElement: typeof renderInElement;
    observe: typeof observe;
};
export default Chem2Line;
export as namespace Chem2Line;
