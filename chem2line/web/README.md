# Chem2Line

把 SMILES 或 MolBlock 转为键线式 SVG，分析分子性质、官能团和立体构型。绘图、批量计算和 3D 构象均可在浏览器本地完成。

## 在博客中自动渲染

把 `assets/` 原样放在站点的 `/chem/` 目录，或将脚本地址换成 CDN 上同一版本的完整文件地址。脚本按自身 URL 查找其余文件，支持子路径。

```html
<script defer src="/chem/chem2line.js" data-auto-render></script>
<p>乙醇 {{smiles:CCO}} 和苯 {{smiles:c1ccccc1}}</p>
```

`data-auto-render` 扫描正文，并监听后续插入的内容和文本变化。可在脚本上加 `data-left="%%" data-right="%%"`，在正文中写 `%%CCO%%`。分隔符是非空的字面字符串，两个标记和 SMILES 应在同一文本节点中。无效或未闭合的标记保留原文。代码块、脚本、样式、表单编辑区、可编辑内容、SVG 和 MathML 会跳过。

只做 2D 绘图时可部署 `chem2line.js`、`runtime.mjs`、`RDKit_minimal.js`、`RDKit_minimal.wasm`。原来的三文件引入方式仍可用：在 `chem2line.js` 前用 `defer` 显式引入 `RDKit_minimal.js`，由它直接加载 WASM。发布时保留对应许可证。

## ESM、npm 与 TypeScript

浏览器可直接导入 `assets/index.mjs`。从仓库根目录执行 `npm pack ./chem2line/web` 生成 npm 安装包。在消费项目中执行 `npm install ./chem2line-1.0.0.tgz`，用 `import Chem2Line, { analyze } from 'chem2line'` 引用。包内附 TypeScript 声明。使用打包器时将包内 `assets/` 作为静态资源完整复制，保留相对路径；可用 import map 将 `chem2line` 指向 `/chem/index.mjs`。Node.js 22.13+ 可直接运行非 DOM 接口。

```js
import Chem2Line, { analyze } from '/chem/index.mjs';

const svg = await Chem2Line.toSVG('CCO', { width: 240, height: 160 });
const result = await analyze('C[C@H](O)C(=O)O');
console.log(result.formula, result.descriptors.tpsa, result.stereo);
console.log(await Chem2Line.functionalGroups('CC(=O)OC'));
console.log(await Chem2Line.similarity('CCO', 'CCCO'));
const highlighted = await Chem2Line.highlight('OCCO', '[OH]');
const block = await Chem2Line.toMolBlock('CCO');
console.log(await Chem2Line.convert(block, 'inchi'));
const model = await Chem2Line.to3D('CCO');
const rows = await Chem2Line.batch(['CCO', 'C1', 'c1ccccc1']);
```

## 接口

下列计算均返回 Promise。`input` 可用 SMILES 或 MolBlock（保留空白标题行）。无效的单分子输入或 SMARTS 抛出 `SyntaxError`。绘图选项传给 RDKit，例如 `width`、`height`、`legend`、`addAtomIndices`、`addStereoAnnotation` 和 `bondLineWidth`。

| 调用 | 结果 |
| --- | --- |
| `toSVG(input, options?)` | SVG 字符串 |
| `analyze(input, options?)` | `svg`、规范 `smiles`、`formula`、全部 RDKit `descriptors`、Morgan 指纹 `fingerprint`、`stereo` 和 `groups` |
| `functionalGroups(input)` | 常见官能团数组，每项含 `name`、`smarts` 和 `matches` |
| `search(input, smarts)` | 匹配数组，每项为 `{ atoms, bonds }`，无匹配时返回 `[]` |
| `highlight(input, smarts, options?)` | 高亮所有匹配的 SVG |
| `similarity(input, other)` | 半径为 2 的 Morgan 位指纹的 Tanimoto 系数，范围 0–1 |
| `convert(input, format)` | 输出格式：`smiles`、`molblock`、`inchi` 或 `inchikey` |
| `toMolBlock(input)` | MolBlock 文本 |
| `to3D(smiles)` | `{ smiles, atoms, bonds, optimized }`。原子含元素和三维坐标，键含端点索引、键级和芳香性。`optimized` 表示 MMFF94 是否收敛 |
| `batch(inputs, options?)` | 按输入顺序返回 `{ input, smiles, svg, formula, descriptors }` 或 `{ input, error }`，单项错误保留在对应行 |

分子式使用 Hill 顺序，显示净电荷，同位素按元素合并。原子和键索引从 0 开始，对应原始输入的 RDKit 分子图。`stereo.atoms` 列出手性中心及其标签（`?` 表示待定），`stereo.bonds` 列出已指定构型的双键端点和 E/Z 标签。官能团按内置 SMARTS 规则识别，可用 `search` 自定义查询。当前 RDKit 每条查询最多返回 1000 个唯一匹配。

首次需要时加载 RDKit；也可用 `await Chem2Line.init()` 预加载。网页端通过带 RDKit 版本的 URL 使用浏览器 HTTP 缓存，并在同一页面复用编译结果。批量分析按可用核心数使用最多两个 Worker，各有独立 WASM 堆。3D 独立加载 OpenChemLib，使用单独的 Worker。跨域托管需允许 CORS；使用 CSP 时允许相应脚本、WASM、资源请求和跨域加载 Worker 所需的 `blob:`。

手动控制 DOM 渲染时，省略 `data-auto-render`：

```js
const article = document.querySelector('article');
const options = { left: '%%', right: '%%', width: 200, height: 120 };
const count = await Chem2Line.renderInElement(article, options); // 单次扫描，返回替换数量
const observer = Chem2Line.observe(article, options); // 扫描并监听新增内容
// 在文章卸载时调用 observer.disconnect()
```

## 部署完整网页

推送网页版改动到 `main` 后，[GitHub Actions](../../.github/workflows/pages.yml) 将静态文件同步到 `pages` 分支根目录。也可以在 Actions 中选择 **Publish Chem2Line web**，从 `main` 手动运行。`pages` 由 CI 维护，手动添加的文件会在下次发布时被清除。

在 Cloudflare Pages 连接此仓库，生产分支选择 `pages`，框架选 `None`，构建命令和根目录留空，输出目录填 `/`。关闭其他分支的预览部署。站点包含中文名称库、运行资源和 `_headers`，可直接发布。

本地可在仓库根目录使用任意 HTTP 静态服务器，以 JavaScript MIME 类型提供 `.js` 和 `.mjs`，以 `application/wasm` 提供 `.wasm`，例如：

```sh
python -m http.server 8000 --directory chem2line/web
```

打开 <http://localhost:8000/>，加载 `CCO`。点击键线式下方的“分子性质”“子结构搜索”或“相似度”展开工具。格式转换和批量分析可直接展开使用。取消“自动生成 3D”可仅使用二维工具。3D 使用 [OpenChemLib 9.26.0](assets/openchemlib/LICENSE) 生成含氢构象，尝试 MMFF94 优化，Three.js 通过 WebGL 显示。

主输入框、相似度和批量分析均可输入名称、分子式或 SMILES。批量分析每行一个，例如 `ethanol`、`C2H6O` 和 `CCO` 可混用。若有多个匹配结果，选择具体结构后再计算。

浏览器先解析 SMILES，再查询同站点的 `names-zh.json`。首次查名称时加载一次，支持简繁体和别名，例如“阿司匹林”“乙酰水杨酸”“乙醯水楊酸”。关闭“联网访问 PubChem”后仍可查本地名称。“强制 SMILES”跳过名称库和联网回退。

“联网访问 PubChem”默认开启。本地未命中的输入和“获取标准命名”由浏览器直接查询 PubChem。控制台可使用 `chem2line('status')`、`chem2line('pubchem off')`、`chem2line('force-smiles on')`、`chem2line('debug on')` 和 `chem2line('logs on')`。

### 中文名称库

数据来自 [Wikidata 结构化数据（CC0）](https://www.wikidata.org/wiki/Wikidata:Licensing)。通过 [QLever](https://qlever.dev/wikidata) 提取带 SMILES、InChI、InChIKey 或 PubChem CID 的条目的中文标签和别名，包含 `zh` 各地区变体。优先使用带立体信息的 SMILES，再取普通 SMILES 或用 RDKit 转换 InChI。缺少可用结构时按 CID 或 InChIKey 从 [PubChem](https://pubchem.ncbi.nlm.nih.gov/) 补充。葡萄糖采用 [CID 5793](https://pubchem.ncbi.nlm.nih.gov/compound/5793)。

快照包含 33,835 个归一化名称（含简繁转换），其中 33,739 个可在本地匹配结构。其余名称保留标识符，供区分“已收录但暂无可用结构”和“未收录”。同名多结构时需手动选择，`Q` 开头的编号对应 Wikidata 条目。

两种 SMILES 的分子式冲突时，结合 PubChem 的名称和结构核对，例如[叶绿素 a](https://pubchem.ncbi.nlm.nih.gov/compound/12085802) 和[环癸烷](https://pubchem.ncbi.nlm.nih.gov/compound/9267)。结构解析通过只说明 RDKit 能读入，名称和结构的对应关系仍取决于数据源。
