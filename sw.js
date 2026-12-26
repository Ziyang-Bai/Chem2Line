const release = '4d80ba2e4e0f791894beb556089852cf1bc10a31';
const scope = self.registration.scope;
const prefix = 'chem2line:' + scope + ':';
const cacheName = prefix + release;
const names = new URL('names-zh.json', scope);
const index = new URL('index.html', scope).href;
const files = new Set([
    './', 'app.js', 'history.js', 'offline.js', 'pubchem.js', 'viewer3d.js', 'tools.js', 'tools.css',
    'assets/chem2line.js', 'assets/analysis.mjs', 'assets/compute.mjs', 'assets/conformer.mjs',
    'assets/index.mjs', 'assets/runtime.mjs', 'assets/worker.js', 'assets/three.min.js',
    'assets/RDKit_minimal.js', 'assets/RDKit_minimal.wasm?v=2025.03.4',
    'assets/openchemlib/openchemlib.js', 'assets/openchemlib/resources.json'
].map(path => new URL(path, scope).href));

async function download(cache, url) {
    const response = await fetch(url, {
        cache: url.includes('.wasm?') ? 'force-cache' : 'no-cache',
        redirect: 'error'
    });
    // 静态托管可能把不存在的资源也返回为 200 首页。
    const type = response.headers.get('content-type')?.split(';')[0];
    const valid = url === scope ? type === 'text/html'
        : url.endsWith('.css') ? type === 'text/css'
        : url.endsWith('.json') ? type === 'application/json'
        : url.includes('.wasm?') ? type === 'application/wasm' || type === 'application/octet-stream'
        : type === 'text/javascript' || type === 'application/javascript';
    if (response.status !== 200 || !valid) throw new Error('资源加载失败：' + url);
    await cache.put(url, response);
}

async function precache(refresh) {
    const cache = await caches.open(cacheName);
    const missing = refresh ? files : new Set(files);
    if (!refresh) {
        for (const request of await cache.keys()) missing.delete(request.url);
    }
    await Promise.all(Array.from(missing, url => download(cache, url)));
}

self.addEventListener('install', event => {
    event.waitUntil(precache(true).then(() => self.skipWaiting()));
});

self.addEventListener('message', event => {
    if (event.data !== 'offline') return;
    event.waitUntil(precache(false).then(
        () => event.source.postMessage({ offline: true }),
        () => event.source.postMessage({ offline: false })
    ));
});

self.addEventListener('activate', event => {
    event.waitUntil((async () => {
        const keys = await caches.keys();
        await Promise.all(keys.filter(key => key.startsWith(prefix) && key !== cacheName)
            .map(key => caches.delete(key)));
        await self.clients.claim();
    })());
});

async function serve(request, url) {
    if (release === 'dev' && navigator.onLine && !url.includes('.wasm?')) {
        try {
            const response = await fetch(request);
            if (response.ok) return response;
        } catch {
            // 本地调试优先读取工作目录，断网后仍可使用安装时的副本。
        }
    }
    return await caches.match(url, { cacheName }) || fetch(request);
}

self.addEventListener('fetch', event => {
    const { request } = event;
    if (request.method !== 'GET' || !request.url.startsWith(scope) || request.headers.has('range')) return;
    const url = new URL(request.url);
    // 名称库由页面校验索引后写入，保留版本参数和备用站点的结果。
    if (url.pathname === names.pathname) {
        if (request.cache !== 'no-store') {
            event.respondWith(caches.match(request, { cacheName: 'chem2line-names' })
                .then(saved => saved || fetch(request)));
        }
        return;
    }
    if (request.mode === 'navigate') url.search = '';
    const key = url.href === index ? scope : url.href;
    if (files.has(key)) event.respondWith(serve(request, key));
});
