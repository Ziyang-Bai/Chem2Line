import { wasmModule } from './runtime.mjs';

const url = new URL('./worker.js', import.meta.url);
let modelWorker;
let nextId = 0;

function createWorker() {
    if (url.origin === location.origin) return new Worker(url);
    // 从 CDN 加载时 Worker 入口必须与页面同源。
    const blob = new Blob([`importScripts(${JSON.stringify(url.href)})`], { type: 'text/javascript' });
    const entry = URL.createObjectURL(blob);
    try {
        return new Worker(entry);
    } finally {
        URL.revokeObjectURL(entry);
    }
}

function run(worker, job) {
    const id = ++nextId;
    const listeners = new AbortController();
    const { signal } = listeners;
    return new Promise((resolve, reject) => {
        worker.addEventListener('message', ({ data }) => {
            if (data.id !== id) return;
            if (data.error) reject(new Error(data.error));
            else resolve(data.result);
        }, { signal });
        worker.addEventListener('error', event => {
            if (worker === modelWorker) modelWorker = null;
            worker.terminate();
            reject(new Error(event.message || '计算模块加载失败'));
        }, { signal });
        worker.postMessage({ id, base: url.href, ...job });
    }).finally(() => listeners.abort());
}

export async function to3D(smiles) {
    if (typeof document === 'undefined') {
        const { generate } = await import('./conformer.mjs');
        return generate(smiles);
    }
    if (!modelWorker) modelWorker = createWorker();
    return run(modelWorker, { smiles });
}

export async function batch(inputs, options) {
    const wasm = await wasmModule();
    // 每个实例有独立的 WASM 堆；共享编译结果，限制同时驻留的堆数。
    const count = Math.min(inputs.length, navigator.hardwareConcurrency || 1, 2);
    const size = Math.ceil(inputs.length / count);
    const tasks = [];
    for (let i = 0; i < inputs.length; i += size) {
        const worker = createWorker();
        const job = { inputs: inputs.slice(i, i + size), options, wasm };
        tasks.push(run(worker, job).finally(() => worker.terminate()));
    }
    return (await Promise.all(tasks)).flat();
}
