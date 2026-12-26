function openHistory() {
    return new Promise((resolve, reject) => {
        const request = indexedDB.open('chem2line', 1);
        request.onupgradeneeded = () => {
            const store = request.result.createObjectStore('history', { autoIncrement: true });
            store.createIndex('smiles', 'smiles', { unique: true });
        };
        request.onerror = () => reject(request.error);
        request.onsuccess = () => resolve(request.result);
    });
}

export function setupHistory(root, load) {
    const enabled = root.querySelector('input');
    const status = root.querySelector('[role="status"]');
    const clear = root.querySelector('#history-clear');
    const more = root.querySelector('#history-more');
    const empty = root.querySelector('#history-empty');
    const list = root.querySelector('ol');
    const rows = new Map();
    let database;

    try {
        enabled.checked = localStorage.getItem('chem2line_history') !== '0';
    } catch (error) {
        enabled.checked = false;
        status.textContent = '无法读取记录设置';
    }
    enabled.onchange = () => {
        try {
            localStorage.setItem('chem2line_history', enabled.checked ? '1' : '0');
        } catch (error) {
            status.textContent = '记录设置仅本页有效';
        }
    };

    async function run(mode, action, display) {
        try {
            if (!database) {
                database = openHistory().then(db => {
                    db.onversionchange = () => {
                        db.close();
                        database = null;
                    };
                    return db;
                }, error => {
                    database = null;
                    throw error;
                });
            }
            const db = await database;
            await new Promise((resolve, reject) => {
                const transaction = db.transaction('history', mode);
                transaction.oncomplete = resolve;
                transaction.onabort = () => reject(transaction.error);
                action(transaction.objectStore('history'));
            });
        } catch (error) {
            status.textContent = mode === 'readonly' ? '读取历史记录失败' : '更新历史记录失败';
            return;
        }
        if (!root.open) return;
        display();
        clear.disabled = !rows.size && more.hidden;
        empty.hidden = !clear.disabled;
    }

    function reset() {
        rows.clear();
        list.replaceChildren();
        more.hidden = true;
    }

    function show({ text, smiles, time }, first) {
        const row = document.createElement('li');
        const recall = document.createElement('button');
        recall.textContent = '加载';
        recall.onclick = () => load(smiles, '已从历史记录加载', text);
        const remove = document.createElement('button');
        remove.textContent = '删除';
        remove.onclick = () => update(smiles);
        row.append(recall, ' ', remove, ' ', new Date(time).toLocaleString(), ' ', text);
        if (text !== smiles) row.append(' 规范：' + smiles);
        if (first) list.prepend(row);
        else list.append(row);
        rows.set(smiles, row);
    }

    async function read(before) {
        more.disabled = true;
        const items = [];
        let next;
        await run('readonly', store => {
            const range = before ? IDBKeyRange.upperBound(before) : null;
            const request = store.openCursor(range, 'prev');
            request.onsuccess = () => {
                const cursor = request.result;
                if (!cursor) return;
                if (items.length === 20) {
                    next = cursor.key;
                    return;
                }
                items.push(cursor.value);
                cursor.continue();
            };
        }, () => {
            if (!before) reset();
            for (const item of items) show(item, false);
            more.hidden = !next;
            more.onclick = () => read(next);
        });
        more.disabled = false;
    }

    function update(smiles, item) {
        return run('readwrite', store => {
            const request = store.index('smiles').getKey(smiles);
            request.onsuccess = () => {
                if (request.result !== undefined) store.delete(request.result);
                if (item) store.add(item);
            };
        }, () => {
            rows.get(smiles)?.remove();
            rows.delete(smiles);
            if (item) show(item, true);
        });
    }

    clear.onclick = () => {
        if (confirm('清空全部查询历史？')) run('readwrite', store => store.clear(), reset);
    };
    root.ontoggle = () => {
        if (root.open) read();
        else reset();
    };
    if (root.open) read();

    return function record(text, smiles) {
        if (enabled.checked) return update(smiles, { text, smiles, time: Date.now() });
    };
}
