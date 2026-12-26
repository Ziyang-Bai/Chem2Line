const status = document.getElementById('offline-status');
const script = new URL('./sw.js', import.meta.url);
let ready = false;
let namesReady;
let updated = false;

function showStatus() {
    if (!ready) return;
    const text = namesReady === undefined ? '正在缓存名称库…'
        : namesReady ? '可离线使用' : '可离线使用（名称库未缓存）';
    status.textContent = text + (updated ? '，刷新可更新' : '');
}

export function namesCached() {
    namesReady = true;
    showStatus();
}

export async function setupOffline(namesURL, loadNames) {
    if (!navigator.serviceWorker || !globalThis.caches) {
        status.textContent = '不支持离线缓存';
        return;
    }
    const workers = navigator.serviceWorker;
    status.textContent = '正在缓存离线资源…';
    let controller;
    function checkController() {
        if (workers.controller?.scriptURL !== script.href || workers.controller === controller) return;
        updated = !!controller;
        controller = workers.controller;
        controller.postMessage('offline');
    }
    workers.addEventListener('message', event => {
        if (event.source !== controller || typeof event.data?.offline !== 'boolean') return;
        ready = event.data.offline;
        if (ready) showStatus();
        else status.textContent = '离线缓存失败';
    });
    workers.addEventListener('controllerchange', checkController);
    checkController();
    try {
        const registration = await workers.register(script, { updateViaCache: 'none' });
        checkController();
        const worker = registration.installing;
        worker?.addEventListener('statechange', () => {
            if (worker.state === 'redundant' && !controller) status.textContent = '离线缓存失败';
        });
    } catch (error) {
        if (!controller) {
            status.textContent = '离线缓存失败';
            console.warn('离线缓存失败：', error);
            return;
        }
    }

    async function warmNames() {
        if (namesReady) return;
        try {
            if (await caches.match(namesURL, { cacheName: 'chem2line-names' })) {
                namesCached();
                return;
            }
            await loadNames();
        } catch (error) {
            console.warn('名称库缓存失败：', error);
        }
        namesReady ??= false;
        showStatus();
    }
    window.addEventListener('online', warmNames);
    await warmNames();
}
