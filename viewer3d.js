import './assets/three.min.js';

const canvas = document.getElementById('viewer');
const status = document.getElementById('model-status');
let last3DData = null;
let currentSmiles = null;

let renderer = null;
try {
    renderer = new THREE.WebGLRenderer({ canvas, antialias: true });
    document.getElementById('webgl-light').className = 'health-light light-green';
    document.getElementById('webgl-health-text').textContent = 'WebGL 正常';
} catch (e) {
    status.textContent = 'WebGL 初始化失败，无法显示 3D 模型';
    console.warn('WebGL 初始化失败', e);
}
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(75, 1, 0.1, 1000);
const light = new THREE.PointLight(0xffffff, 1.5);
light.position.set(10, 10, 10);
scene.add(light);

const atomColors = {
    H: 0xffffff, C: 0x00ffff, N: 0x0000ff, O: 0xff0000, F: 0x00ff00,
    Cl: 0x00ff00, Br: 0x8b0000, I: 0x9400d3, S: 0xffff00, P: 0xffa500
};
const vdwRadii = {
    H: 1.2, C: 1.7, N: 1.55, O: 1.52, F: 1.47,
    Cl: 1.75, Br: 1.85, I: 1.98, S: 1.8, P: 1.8
};
const defaultVdwRadius = 1.5;
const bondColor = 0x808080;

let moleculeGroup = new THREE.Group();
scene.add(moleculeGroup);
camera.position.z = 20;

export function resizeViewer(size) {
    if (renderer) renderer.setSize(size, size);
}

function clearModel() {
    for (const child of moleculeGroup.children) {
        if (!child.isSprite) child.geometry.dispose();
        child.material.map?.dispose();
        child.material.dispose();
    }
    moleculeGroup.clear();
}

export async function showModel(smiles) {
    currentSmiles = smiles;
    last3DData = null;
    clearModel();
    if (!renderer) return;
    status.textContent = '';
    if (!smiles) return;
    status.textContent = '正在本地生成 3D 构象…';
    try {
        const data = await Chem2Line.to3D(smiles);
        if (smiles !== currentSmiles) return;
        last3DData = data;
        status.textContent = data.atoms.length + ' 个原子，' + data.bonds.length + ' 个键' +
            (data.optimized ? ' · MMFF94 已优化' : ' · 初始构象');
        renderMolecule(data);
    } catch (error) {
        if (smiles === currentSmiles) status.textContent = '3D 构象生成失败：' + error.message;
    }
}

for (const id of ['modelType', 'showBondAngles', 'showSurface']) {
    document.getElementById(id).addEventListener('change', () => {
        if (last3DData) renderMolecule(last3DData);
    });
}

function renderMolecule(data) {
    clearModel();
    const { atoms, bonds } = data;
    const modelType = document.getElementById('modelType').value;
    const showBondAngles = document.getElementById('showBondAngles').checked;
    const showSurface = document.getElementById('showSurface').checked;

    const atomPositions = atoms.map(a => new THREE.Vector3(a.x, a.y, a.z));
    const atomBonds = Array.from({ length: atoms.length }, () => []);
    for (const { start, end } of bonds) {
        atomBonds[start].push(end);
        atomBonds[end].push(start);
    }

    // 绘制原子
    atoms.forEach((atom, i) => {
        let radius = 0.5;
        if (modelType === 'space_filling') {
            radius = (vdwRadii[atom.symbol] || defaultVdwRadius) * 0.8;
        } else if (atom.symbol === 'H') {
            radius = 0.3;
        }

        const geometry = new THREE.SphereGeometry(radius, 24, 24);
        const material = new THREE.MeshPhongMaterial({ color: atomColors[atom.symbol] || 0xff69b4 });
        const sphere = new THREE.Mesh(geometry, material);
        sphere.position.copy(atomPositions[i]);
        moleculeGroup.add(sphere);

        // 绘制构型多面体 (例如 CH4 的正四面体)
        if (showSurface && atomBonds[i].length >= 3) {
            const neighbors = atomBonds[i].map(idx => atomPositions[idx]);
            const polyGeom = new THREE.BufferGeometry();
            const vertices = [];
            // 简单的多面体：连接所有外围原子。对于 sp3/sp2 等常见构型，这能很好展示
            for (let j = 0; j < neighbors.length; j++) {
                for (let k = j + 1; k < neighbors.length; k++) {
                    for (let l = k + 1; l < neighbors.length; l++) {
                        vertices.push(neighbors[j].x, neighbors[j].y, neighbors[j].z);
                        vertices.push(neighbors[k].x, neighbors[k].y, neighbors[k].z);
                        vertices.push(neighbors[l].x, neighbors[l].y, neighbors[l].z);
                    }
                }
            }
            if (vertices.length > 0) {
                polyGeom.setAttribute('position', new THREE.Float32BufferAttribute(vertices, 3));
                polyGeom.computeVertexNormals();
                const polyMat = new THREE.MeshPhongMaterial({
                    color: atomColors[atom.symbol] || 0xcccccc,
                    transparent: true,
                    opacity: 0.3,
                    side: THREE.DoubleSide
                });
                moleculeGroup.add(new THREE.Mesh(polyGeom, polyMat));
            }
        }
    });

    // 绘制键
    if (modelType !== 'space_filling') {
        bonds.forEach(bond => {
            const start = atomPositions[bond.start], end = atomPositions[bond.end];
            const dir = new THREE.Vector3().subVectors(end, start);
            const length = dir.length();
            const axis = dir.clone().normalize();
            const up = new THREE.Vector3(0, 1, 0);
            const quaternion = new THREE.Quaternion().setFromUnitVectors(up, axis);
            const center = new THREE.Vector3((start.x + end.x) / 2, (start.y + end.y) / 2, (start.z + end.z) / 2);
            const bondType = Math.round(bond.type || 1);

            if (bond.aromatic) {
                const geom = new THREE.CylinderGeometry(0.05, 0.05, length, 12);
                const mat = new THREE.MeshPhongMaterial({ color: 0xA0522D });
                const m = new THREE.Mesh(geom, mat);
                m.position.copy(center);
                m.setRotationFromQuaternion(quaternion);
                moleculeGroup.add(m);
            } else if (bondType > 1) {
                let perp = new THREE.Vector3(dir.y, -dir.x, 0);
                if (perp.length() < 1e-3) perp = new THREE.Vector3(0, dir.z, -dir.y);
                perp.normalize().multiplyScalar(0.15);
                for (let k = 0; k < bondType; k++) {
                    const offset = k - Math.floor((bondType - 1) / 2);
                    const geom = new THREE.CylinderGeometry(0.08, 0.08, length, 12);
                    const mat = new THREE.MeshPhongMaterial({ color: bondColor });
                    const m = new THREE.Mesh(geom, mat);
                    m.position.set(center.x + offset * perp.x, center.y + offset * perp.y, center.z + offset * perp.z);
                    m.setRotationFromQuaternion(quaternion);
                    moleculeGroup.add(m);
                }
            } else {
                const geom = new THREE.CylinderGeometry(0.12, 0.12, length, 12);
                const mat = new THREE.MeshPhongMaterial({ color: bondColor });
                const m = new THREE.Mesh(geom, mat);
                m.position.copy(center);
                m.setRotationFromQuaternion(quaternion);
                moleculeGroup.add(m);
            }
        });
    }

    // 显示键角弧度与数值
    if (showBondAngles) {
        atomBonds.forEach((neighbors, i) => {
            if (neighbors.length >= 2) {
                for (let j = 0; j < neighbors.length; j++) {
                    for (let k = j + 1; k < neighbors.length; k++) {
                        const v1 = new THREE.Vector3().subVectors(atomPositions[neighbors[j]], atomPositions[i]);
                        const v2 = new THREE.Vector3().subVectors(atomPositions[neighbors[k]], atomPositions[i]);
                        const angle = v1.angleTo(v2);
                        const angleDeg = Math.round(angle * 180 / Math.PI);

                        if (angleDeg > 10) {
                            // 绘制数值标签
                            const labelPos = new THREE.Vector3().addVectors(v1.clone().normalize(), v2.clone().normalize()).normalize().multiplyScalar(1.2).add(atomPositions[i]);
                            moleculeGroup.add(createLabel(angleDeg + "°", labelPos));

                            // 绘制键角弧线
                            const arcRadius = 0.8;
                            const normal = new THREE.Vector3().crossVectors(v1, v2).normalize();
                            const arcPoints = [];
                            for (let step = 0; step <= 15; step++) {
                                const a = (step / 15) * angle;
                                const p = v1.clone().normalize().applyAxisAngle(normal, a).multiplyScalar(arcRadius).add(atomPositions[i]);
                                arcPoints.push(p);
                            }
                            const arcGeom = new THREE.BufferGeometry().setFromPoints(arcPoints);
                            const arcMat = new THREE.LineBasicMaterial({ color: 0xffff00, linewidth: 2 });
                            moleculeGroup.add(new THREE.Line(arcGeom, arcMat));
                        }
                    }
                }
            }
        });
    }
}

function createLabel(text, position) {
    const canvas = document.createElement('canvas');
    const context = canvas.getContext('2d');
    canvas.width = 64; canvas.height = 64;
    context.font = 'Bold 24px Arial';
    context.fillStyle = 'yellow';
    context.textAlign = 'center';
    context.fillText(text, 32, 40);

    const texture = new THREE.CanvasTexture(canvas);
    const spriteMaterial = new THREE.SpriteMaterial({ map: texture });
    const sprite = new THREE.Sprite(spriteMaterial);
    sprite.position.copy(position);
    sprite.scale.set(1, 1, 1);
    return sprite;
}

const joystickContainer = document.getElementById("joystick-container");
const joystick = document.getElementById("joystick");
const cameraJoystickContainer = document.getElementById("camera-joystick-container");
const cameraJoystick = document.getElementById("camera-joystick");
const zoomSlider = document.getElementById("zoom-slider");

// Joystick setup function (from olds template)
function setupJoystick(container, joystickEl, callback) {
    let active = false;
    let start = { x: 0, y: 0 };
    let touchId = null;

    // Mouse events
    container.addEventListener("mousedown", (event) => {
        event.preventDefault(); // 阻止页面滚动
        active = true;
        start = { x: event.clientX, y: event.clientY };
    });

    container.addEventListener("mousemove", (event) => {
        if (!active) return;
        event.preventDefault(); // 阻止页面滚动
        handleMove(event.clientX, event.clientY);
    });

    container.addEventListener("mouseup", (event) => {
        event.preventDefault(); // 阻止页面滚动
        active = false;
        resetJoystick();
    });

    container.addEventListener("mouseleave", (event) => {
        if (active) {
            event.preventDefault(); // 阻止页面滚动
            active = false;
            resetJoystick();
        }
    });

    // Touch events
    container.addEventListener("touchstart", (event) => {
        if (event.touches.length > 1) return; // Ignore multi-touch
        event.preventDefault(); // 阻止页面滚动
        active = true;
        touchId = event.touches[0].identifier;
        start = {
            x: event.touches[0].clientX,
            y: event.touches[0].clientY
        };
    });

    container.addEventListener("touchmove", (event) => {
        if (!active) return;
        event.preventDefault(); // 阻止页面滚动

        // Find the correct touch point
        const touch = Array.from(event.touches).find(t => t.identifier === touchId);
        if (!touch) return;

        handleMove(touch.clientX, touch.clientY);
    });

    container.addEventListener("touchend", (event) => {
        const touch = Array.from(event.changedTouches).find(t => t.identifier === touchId);
        if (!touch) return;

        event.preventDefault(); // 阻止页面滚动
        active = false;
        resetJoystick();
    });

    function handleMove(clientX, clientY) {
        const deltaX = clientX - start.x;
        const deltaY = clientY - start.y;

        const maxDistance = 30;
        const distance = Math.min(maxDistance, Math.sqrt(deltaX ** 2 + deltaY ** 2));
        const angle = Math.atan2(deltaY, deltaX);

        joystickEl.style.transform = `translate(${distance * Math.cos(angle)}px, ${distance * Math.sin(angle)}px)`;

        // Call the callback with normalized values (-1 to 1)
        const normalizedX = deltaX / maxDistance;
        const normalizedY = deltaY / maxDistance;
        callback(normalizedX, normalizedY);
    }

    function resetJoystick() {
        joystickEl.style.transform = "translate(0, 0)";
        callback(0, 0);
    }
}

// Initialize joysticks using olds implementation
setupJoystick(joystickContainer, joystick, (x, y) => {
    moleculeGroup.rotation.y += x * 0.05;
    moleculeGroup.rotation.x += y * 0.05;
});

setupJoystick(cameraJoystickContainer, cameraJoystick, (x, y) => {
    camera.position.x += x * 0.5;
    camera.position.y -= y * 0.5;
});

// Zoom slider logic
zoomSlider.addEventListener("input", (event) => {
    camera.position.z = event.target.value;
});

// Add touch support for zoom slider
zoomSlider.addEventListener("touchmove", (event) => {
    camera.position.z = event.target.value;
});

// ─── 3D Canvas 交互增强（鼠标与触摸） ───
(function() {
    let isDragging = false;
    let dragButton = -1; // 0: left, 2: right
    let lastMouseX = 0, lastMouseY = 0;

    // 禁用右键菜单
    canvas.addEventListener('contextmenu', e => e.preventDefault());

    // 鼠标按下
    canvas.addEventListener('mousedown', e => {
        isDragging = true;
        dragButton = e.button;
        lastMouseX = e.clientX;
        lastMouseY = e.clientY;
    });

    // 鼠标移动
    window.addEventListener('mousemove', e => {
        if (!isDragging) return;
        const dx = e.clientX - lastMouseX;
        const dy = e.clientY - lastMouseY;

        if (dragButton === 0) { // 左键旋转
            moleculeGroup.rotation.y += dx * 0.01;
            moleculeGroup.rotation.x += dy * 0.01;
        } else if (dragButton === 2) { // 右键平移
            camera.position.x -= dx * 0.02;
            camera.position.y += dy * 0.02;
        }

        lastMouseX = e.clientX;
        lastMouseY = e.clientY;
    });

    // 鼠标松开
    window.addEventListener('mouseup', () => {
        isDragging = false;
        dragButton = -1;
    });

    // 鼠标滚轮缩放
    canvas.addEventListener('wheel', e => {
        e.preventDefault();
        const delta = e.deltaY > 0 ? 1 : -1;
        camera.position.z = Math.max(1, Math.min(50, camera.position.z + delta));
        zoomSlider.value = Math.round(camera.position.z);
    }, { passive: false });

    // ─── 触摸手势 ───
    let touchStartX = 0, touchStartY = 0;
    let lastPinchDist = 0;
    let lastTouchMidX = 0, lastTouchMidY = 0;
    let touchMode = 0; // 0: none, 1: rotate (1 finger), 2: zoom/pan (2 fingers)

    canvas.addEventListener('touchstart', e => {
        e.preventDefault();
        if (e.touches.length === 1) {
            touchMode = 1;
            touchStartX = e.touches[0].clientX;
            touchStartY = e.touches[0].clientY;
        } else if (e.touches.length === 2) {
            touchMode = 2;
            const dx = e.touches[0].clientX - e.touches[1].clientX;
            const dy = e.touches[0].clientY - e.touches[1].clientY;
            lastPinchDist = Math.sqrt(dx * dx + dy * dy);
            lastTouchMidX = (e.touches[0].clientX + e.touches[1].clientX) / 2;
            lastTouchMidY = (e.touches[0].clientY + e.touches[1].clientY) / 2;
        }
    }, { passive: false });

    canvas.addEventListener('touchmove', e => {
        e.preventDefault();
        if (touchMode === 1 && e.touches.length === 1) {
            // 单指旋转
            const dx = e.touches[0].clientX - touchStartX;
            const dy = e.touches[0].clientY - touchStartY;
            moleculeGroup.rotation.y += dx * 0.01;
            moleculeGroup.rotation.x += dy * 0.01;
            touchStartX = e.touches[0].clientX;
            touchStartY = e.touches[0].clientY;
        } else if (touchMode === 2 && e.touches.length === 2) {
            // 双指缩放与平移
            const dx = e.touches[0].clientX - e.touches[1].clientX;
            const dy = e.touches[0].clientY - e.touches[1].clientY;
            const dist = Math.sqrt(dx * dx + dy * dy);
            const midX = (e.touches[0].clientX + e.touches[1].clientX) / 2;
            const midY = (e.touches[0].clientY + e.touches[1].clientY) / 2;

            // 缩放
            if (lastPinchDist > 0) {
                const scale = dist / lastPinchDist;
                camera.position.z = Math.max(1, Math.min(50, camera.position.z / scale));
                zoomSlider.value = Math.round(camera.position.z);
            }

            // 平移 (双指移动)
            const mdx = midX - lastTouchMidX;
            const mdy = midY - lastTouchMidY;
            camera.position.x -= mdx * 0.02;
            camera.position.y += mdy * 0.02;

            lastPinchDist = dist;
            lastTouchMidX = midX;
            lastTouchMidY = midY;
        }
    }, { passive: false });

    canvas.addEventListener('touchend', () => {
        touchMode = 0;
        lastPinchDist = 0;
    });
})();

if (renderer) renderer.setAnimationLoop(() => renderer.render(scene, camera));
