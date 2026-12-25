self.onmessage = async ({ data }) => {
    const { id, base, inputs, options, wasm, smiles } = data;
    try {
        let result;
        if (inputs) {
            importScripts(new URL('./RDKit_minimal.js', base));
            const [{ instantiate }, { default: Chem2Line }] = await Promise.all([
                import(new URL('./runtime.mjs', base)), import(new URL('./index.mjs', base))
            ]);
            await Chem2Line.init({ instantiateWasm: instantiate(wasm) });
            result = await Chem2Line.batch(inputs, options);
        } else {
            const { generate } = await import(new URL('./conformer.mjs', base));
            result = await generate(smiles);
        }
        self.postMessage({ id, result });
    } catch (error) {
        self.postMessage({ id, error: error.message || String(error) });
    }
};
