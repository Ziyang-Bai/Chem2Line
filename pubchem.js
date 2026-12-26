const base = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/';
const properties = 'property/SMILES,ConnectivitySMILES';

async function request(path, signal, query = {}) {
    const url = new URL(base + path + '/JSON');
    url.search = new URLSearchParams(query);
    const response = await fetch(url, { signal: AbortSignal.any([signal, AbortSignal.timeout(12000)]) })
        .catch(error => {
            if (error instanceof TypeError && !navigator.onLine) throw new Error('离线时无法查询 PubChem');
            throw error;
        });
    if (response.status === 404) return null;
    if (!response.ok) throw new Error('PubChem HTTP ' + response.status);
    return response.json();
}

function structures(data) {
    const rows = data?.PropertyTable?.Properties || [];
    return rows.map(p => ({ id: 'CID ' + p.CID, smiles: p.SMILES || p.IsomericSMILES || p.ConnectivitySMILES }))
        .filter(item => item.smiles);
}

export async function lookup(input, signal) {
    const term = encodeURIComponent(input);
    if (/^\d{2,7}-\d{2}-\d$/.test(input)) {
        const matches = structures(await request(`xref/RN/${term}/${properties}`, signal));
        if (matches.length) return matches.slice(0, 12);
    }
    const isFormula = /^(?:[A-Z][a-z]?\d*)+$/.test(input);
    // 名称索引中的分子式别名可能只指向一种异构体。
    if (isFormula && /\d/.test(input)) {
        const data = await request(`fastformula/${term}/${properties}`, signal, { MaxRecords: 20 });
        const matches = structures(data);
        if (matches.length) return matches.slice(0, 12);
    }
    const matches = structures(await request(`name/${term}/${properties}`, signal));
    if (matches.length) return matches;

    const kinds = isFormula ? ['name', 'fastformula', 'formula'] : ['name'];
    for (const kind of kinds) {
        const query = kind === 'fastformula' ? { MaxRecords: 20 } : {};
        let data = await request(`${kind}/${term}/cids`, signal, query);
        const key = data?.Waiting?.ListKey;
        for (let i = 0; key && data?.Waiting && i < 20; i++) {
            await new Promise(resolve => setTimeout(resolve, 1000));
            data = await request(`listkey/${encodeURIComponent(key)}/cids`, signal);
        }
        const cids = data?.IdentifierList?.CID;
        if (!cids?.length) continue;
        const results = [];
        for (let i = 0; i < Math.min(cids.length, 100) && results.length < 12; i += 50) {
            const ids = cids.slice(i, i + 50).join(',');
            results.push(...structures(await request(`cid/${ids}/${properties}`, signal)));
        }
        if (results.length) return results.slice(0, 12);
    }
    return [];
}

export async function standardName(smiles, inchiKey, signal) {
    const sources = [{ path: 'smiles', query: { smiles } }];
    if (inchiKey) sources.unshift({ path: 'inchikey/' + encodeURIComponent(inchiKey) });
    for (const { path, query } of sources) {
        const data = await request(`${path}/property/IUPACName`, signal, query);
        const name = data?.PropertyTable?.Properties?.[0]?.IUPACName;
        if (name) return 'IUPAC 名称：' + name;
        const synonyms = await request(`${path}/synonyms`, signal, query);
        const names = synonyms?.InformationList?.Information?.[0]?.Synonym;
        if (names?.length) return '同义词：' + names.slice(0, 5).join(', ');
    }
    return '未查询到 IUPAC 名称，回退标识：' + (inchiKey || smiles);
}
