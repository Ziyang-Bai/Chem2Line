<div align="center">
<p><img width="128" height="128" src="nctl.png" alt="Chem2Line"></p>
<h2>Chem2Line</h2>
<p>在浏览器里生成有机物的键线式！</p>
<img src="chem2linead.gif" alt="Chemistry tools">
</div>

# Chem2Line

![GitHub stars](https://img.shields.io/github/stars/Ziyang-Bai/Chem2Line)
![GitHub forks](https://img.shields.io/github/forks/Ziyang-Bai/Chem2Line)
![GitHub issues](https://img.shields.io/github/issues/Ziyang-Bai/Chem2Line)
![GitHub license](https://img.shields.io/github/license/Ziyang-Bai/Chem2Line)
[![Publish Chem2Line web](https://github.com/Ziyang-Bai/Chem2Line/actions/workflows/pages.yml/badge.svg)](https://github.com/Ziyang-Bai/Chem2Line/actions/workflows/pages.yml)

[打开网页版](https://c2l.efish.top/) · [备用地址](https://chem2line.pages.dev/) · [Python 桌面版源码](https://github.com/Ziyang-Bai/Chem2Line/tree/legacy) · [桌面版下载](https://github.com/Ziyang-Bai/Chem2Line/releases)

**Chem2Line** 将分子式、化合物名称、CAS 号或 SMILES 转换为键线式图像。`main` 是纯前端版本。原来的 Python 程序、XML 数据库和桌面版资源保留在 `legacy` 分支。

## 使用方法

**1. 生成键线式**

输入 `CCO` 或 `乙醇`，点击“加载”。如果输入 `C2H6O` 得到多个结构，点击目标结构下方的“加载”。“强制 SMILES”只按 SMILES 解析输入。

- **分子分析**：展开“分子性质”查看分子式、手性中心、双键构型和 RDKit 描述符。
- **子结构搜索**：选择官能团或输入 SMARTS，例如 `[CX3]=[OX1]`，在图中高亮匹配位置。
- **相似度**：输入另一个分子，比较分子指纹。
- **格式转换**：输入 SMILES 或 MolBlock，输出 SMILES、MolBlock、InChI 或 InChIKey。
- **批量分析**：每行输入一个分子，可混用名称、分子式、CAS 号和 SMILES。
- **3D 分子视图**：切换球棍或比例模型，查看键角和几何构型。左摇杆旋转，右摇杆平移，滑块调整缩放。

**2. 保存图像和分子文件**

在键线式下方点击 PNG、SVG、MOL 或 SDF 直接下载。PNG 和 SVG 保留当前图中的标注与高亮。MOL 和 SDF 导出当前分子的结构，SDF 含一条记录。也可复制 PNG 图片或 SVG 源码。

**3. 查询历史**

展开“查询历史”，可重新加载、删除单条或清空全部记录。浏览器在 IndexedDB 中保存成功加载的输入、规范 SMILES 和时间。同一结构再次加载时移到最前。取消“记录查询”可暂停记录；“重置”保留历史。

**4. 离线使用**

首次联网打开网页，等到页底显示“可离线使用”，再用同一浏览器打开同一地址。绘图、分子分析、3D、批量处理、文件下载和本地中文名查询均可离线使用。若提示“名称库未缓存”，请联网后重新加载名称库。清除站点数据会同时移除离线资源和历史记录。主站与备用站分别保存数据。

“联网访问 PubChem”默认开启。本地未命中的查询和“获取标准命名”需要联网，会将查询内容发送到 PubChem。只使用本地数据时请取消勾选。中文名称库来自 [Wikidata](https://www.wikidata.org/wiki/Wikidata:Licensing) 和 [PubChem](https://pubchem.ncbi.nlm.nih.gov/)，收录部分简繁体名称与别名。

## JavaScript 库与纯前端网页

将 `assets/` 的内容放在站点的 `/chem/` 目录。正文和动态插入的文章都可自动渲染：

```html
<script defer src="/chem/chem2line.js" data-auto-render></script>
<p>乙醇 {{smiles:CCO}} 和苯 {{smiles:c1ccccc1}}</p>
```

也可以直接调用 `await Chem2Line.toSVG('CCO')`。网页使用 RDKit.js 绘图与分析，OpenChemLib 生成三维构象，Three.js 显示模型。

## 部署

使用静态服务器托管仓库根目录，通过 HTTPS 或 `localhost` 访问以启用 Service Worker。服务器需将 `.mjs` 作为 JavaScript、`.wasm` 作为 `application/wasm` 提供。

[GitHub Actions](.github/workflows/pages.yml) 将 `main` 的站点文件发布到 `pages` 分支。Cloudflare Pages 以 `pages` 为生产分支，根目录为 `/`，构建命令留空。

## 许可证

[GPL-3.0](LICENSE)。RDKit 和 OpenChemLib 的许可证随库保存在 `assets/` 下。

## 错误报告/联系

创建一个 [Issue](https://github.com/Ziyang-Bai/Chem2Line/issues) 即可报告错误，或加入 Telegram 群组 [![Join Telegram Channel](https://img.shields.io/badge/Telegram-Chem2Line-2CA5E0?logo=telegram)](https://t.me/Chem2Line)。
