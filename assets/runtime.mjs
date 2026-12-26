let compiled;

async function compile() {
    const url = new URL('./RDKit_minimal.wasm', import.meta.url);
    // 缓存键与随库分发的 RDKit 版本一致，升级时换键。
    url.searchParams.set('v', '2025.03.4');
    const response = await fetch(url, { cache: 'force-cache' });
    if (!response.ok) throw new Error('RDKit WASM HTTP ' + response.status);
    if (response.headers.get('content-type')?.split(';')[0] === 'application/wasm') {
        return WebAssembly.compileStreaming(response);
    }
    return WebAssembly.compile(await response.arrayBuffer());
}

export function wasmModule() {
    if (!compiled) {
        compiled = compile().catch(error => {
            compiled = null;
            throw error;
        });
    }
    return compiled;
}

export function instantiate(module) {
    return (imports, receive) => receive(new WebAssembly.Instance(module, imports), module);
}

export async function load(options = {}) {
    if (typeof document === 'undefined') {
        const { default: init } = await import('./RDKit_minimal.js');
        return init(options);
    }
    const loader = new Promise((resolve, reject) => {
        const script = document.createElement('script');
        script.src = new URL('./RDKit_minimal.js', import.meta.url);
        script.onload = () => resolve(globalThis.initRDKitModule);
        script.onerror = () => reject(new Error('加载 RDKit.js 失败'));
        document.head.appendChild(script);
    });
    const [init, wasm] = await Promise.all([loader, options.wasmBinary ? null : wasmModule()]);
    return init(wasm ? { ...options, instantiateWasm: instantiate(wasm) } : options);
}
