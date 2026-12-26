<div align="center">
<p><img width="128" height="128" src="nctl.png" alt="Chem2Line"></p>
<h1>Chem2Line</h1>
<p>在浏览器里绘制键线式，查看 3D 分子模型。</p>
<img src="chem2linead.gif" alt="Chemistry tools">
</div>

[打开网页版](https://c2l.efish.top/) · [备用地址](https://chem2line.pages.dev/) · [反馈问题](https://github.com/Ziyang-Bai/Chem2Line/issues) · [Telegram](https://t.me/Chem2Line)

输入 SMILES、化合物名称、分子式或 CAS 号，点击“加载”。试试 `CCO`、`乙醇`、`C2H6O` 或 `64-17-5`。

- **分析**：查看分子性质、搜索子结构、比较相似度，支持批量处理和格式转换。
- **导出**：下载 PNG、SVG、MOL 或 SDF。
- **历史**：查询记录保存在当前浏览器，可随时重用、删除或暂停记录。
- **离线**：首次联网打开，等页底显示“可离线使用”，即可在同一浏览器离线访问原地址。

中文名称库来自 [Wikidata](https://www.wikidata.org/wiki/Wikidata:Licensing) 和 [PubChem](https://pubchem.ncbi.nlm.nih.gov/)。默认会将本地未命中的查询发送到 PubChem；仅使用本地数据时，请取消勾选“联网访问 PubChem”。

## 嵌入网页

将 `assets/` 的内容复制到站点的 `/chem/` 目录：

```html
<script defer src="/chem/chem2line.js" data-auto-render></script>
<p>乙醇 {{smiles:CCO}} 和苯 {{smiles:c1ccccc1}}</p>
```

也可调用 `await Chem2Line.toSVG('CCO')` 获取 SVG。

## 部署

用静态服务器托管仓库根目录，通过 HTTPS 或 `localhost` 启用离线功能。`.mjs` 和 `.wasm` 的 MIME 类型分别为 `text/javascript` 和 `application/wasm`。

[自动部署](.github/workflows/pages.yml) · [GPL-3.0](LICENSE)
