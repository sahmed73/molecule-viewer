// Fast renderer for large systems: each atom is one point that a shader draws as a lit sphere with
// correct depth, and bonds are low-detail instanced tubes. It takes the same calls as the studio renderer.
import * as THREE from 'three';
import {drawLabelCanvas} from './molecule-labels.mjs';
import {lightDirection} from './molecule-scene.mjs';

const lighting = `
  vec3 shade(vec3 base, vec3 normal) {
    float diffuse = max(dot(normal, lightDir), 0.0);
    float shine = pow(max(dot(normal, normalize(lightDir + vec3(0.0, 0.0, 1.0))), 0.0), 40.0);
    return base * (0.38 + 0.68 * diffuse * brightness) + vec3(0.18 * shine * brightness);
  }
  vec3 fade(vec3 color, float depth) { return fogOn ? mix(color, fogColor, smoothstep(fogNear, fogFar, depth)) : color; }`;
const uniformText = 'uniform vec3 lightDir; uniform float brightness; uniform bool fogOn; uniform vec3 fogColor; uniform float fogNear; uniform float fogFar; uniform mat4 projection;';

export function createFast(container) {
  const renderer = new THREE.WebGLRenderer({antialias: true, alpha: true, preserveDrawingBuffer: false});
  renderer.outputColorSpace = THREE.LinearSRGBColorSpace;
  const canvas = renderer.domElement;
  canvas.className = 'molecule-studio-canvas';
  container.append(canvas);
  const uniforms = {lightDir: {value: new THREE.Vector3(0, 0, 1)}, brightness: {value: 1}, fogOn: {value: true}, fogColor: {value: new THREE.Color('#ffffff')}, fogNear: {value: 0}, fogFar: {value: 1}, projection: {value: new THREE.Matrix4()}, pixels: {value: 1}, ortho: {value: false}};
  const sphereMaterial = new THREE.ShaderMaterial({
    uniforms,
    vertexShader: `attribute float size; attribute vec3 tint; varying vec3 vTint; varying vec3 vCenter; varying float vRadius; uniform mat4 projection; uniform float pixels; uniform bool ortho;
      void main() { vec4 p = modelViewMatrix * vec4(position, 1.0); vTint = tint; vCenter = p.xyz; vRadius = size; gl_Position = projection * p;
        float depth = ortho ? 1.0 : max(-p.z, 0.01); gl_PointSize = max(1.0, 1.04 * size * projection[1][1] * pixels / depth); }`,
    fragmentShader: `${uniformText} varying vec3 vTint; varying vec3 vCenter; varying float vRadius; ${lighting}
      void main() { vec2 q = (gl_PointCoord * 2.0 - 1.0) * 1.04; q.y = -q.y; float r2 = dot(q, q); if (r2 > 1.0) discard;
        vec3 normal = vec3(q, sqrt(1.0 - r2)); vec3 p = vCenter + normal * vRadius; vec4 clip = projection * vec4(p, 1.0);
        gl_FragDepth = clamp(clip.z / clip.w * 0.5 + 0.5, 0.0, 1.0); gl_FragColor = vec4(fade(shade(vTint, normal), -p.z), 1.0); }`,
  });
  const tubeMaterial = new THREE.ShaderMaterial({
    uniforms,
    vertexShader: `attribute vec3 a; attribute vec3 b; attribute float size; attribute vec3 tint; varying vec3 vTint; varying vec3 vNormal; varying float vDepth; uniform mat4 projection;
      void main() { vec3 axis = b - a; vec3 dir = length(axis) > 1e-6 ? normalize(axis) : vec3(0.0, 1.0, 0.0); vec3 side = normalize(cross(dir, abs(dir.x) < 0.8 ? vec3(1.0, 0.0, 0.0) : vec3(0.0, 1.0, 0.0))); vec3 other = cross(dir, side);
        vec3 out3 = side * position.x + other * position.z; vec4 p = modelViewMatrix * vec4(mix(a, b, position.y + 0.5) + out3 * size, 1.0);
        vTint = tint; vNormal = normalize((modelViewMatrix * vec4(out3, 0.0)).xyz); vDepth = -p.z; gl_Position = projection * p; }`,
    fragmentShader: `${uniformText} varying vec3 vTint; varying vec3 vNormal; varying float vDepth; ${lighting}
      void main() { gl_FragColor = vec4(fade(shade(vTint, normalize(vNormal)), vDepth), 1.0); }`,
    side: THREE.DoubleSide,
  });
  const scene = new THREE.Scene(), labelScene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera();
  const groups = [scene, labelScene].map(parent => { const outer = new THREE.Group(), inner = new THREE.Group(); outer.add(inner); parent.add(outer); return {outer, inner}; });
  let labels = [], settings = null;
  const tintCache = new Map();
  const tint = hex => { if (!tintCache.has(hex)) { const v = parseInt(String(hex).slice(1), 16) || 0; tintCache.set(hex, [(v >> 16 & 255) / 255, (v >> 8 & 255) / 255, (v & 255) / 255]); } return tintCache.get(hex); };

  function setScene({spheres, cylinders}) {
    const model = groups[0].inner;
    for (const child of [...model.children]) { model.remove(child); child.geometry.dispose(); }
    if (spheres.length) {
      const position = new Float32Array(spheres.length * 3), size = new Float32Array(spheres.length), color = new Float32Array(spheres.length * 3);
      spheres.forEach((s, i) => { position.set(s.center, 3 * i); size[i] = s.radius; color.set(tint(s.color), 3 * i); });
      const geometry = new THREE.BufferGeometry();
      geometry.setAttribute('position', new THREE.BufferAttribute(position, 3)); geometry.setAttribute('size', new THREE.BufferAttribute(size, 1)); geometry.setAttribute('tint', new THREE.BufferAttribute(color, 3));
      const points = new THREE.Points(geometry, sphereMaterial); points.frustumCulled = false; model.add(points);
    }
    if (cylinders.length) {
      const tube = new THREE.CylinderGeometry(1, 1, 1, 8, 1, true), geometry = new THREE.InstancedBufferGeometry();
      geometry.index = tube.index; geometry.setAttribute('position', tube.attributes.position); geometry.instanceCount = cylinders.length;
      const a = new Float32Array(cylinders.length * 3), b = new Float32Array(cylinders.length * 3), size = new Float32Array(cylinders.length), color = new Float32Array(cylinders.length * 3);
      cylinders.forEach((c, i) => { a.set(c.start, 3 * i); b.set(c.end, 3 * i); size[i] = c.radius; color.set(tint(c.color), 3 * i); });
      for (const [name, data, width] of [['a', a, 3], ['b', b, 3], ['size', size, 1], ['tint', color, 3]]) geometry.setAttribute(name, new THREE.InstancedBufferAttribute(data, width));
      const mesh = new THREE.Mesh(geometry, tubeMaterial); mesh.frustumCulled = false; model.add(mesh);
    }
  }

  return {
    canvas, setScene,
    setSettings(next) {
      settings = next;
      uniforms.lightDir.value.set(...lightDirection(next.key.azimuth, next.key.elevation)); uniforms.brightness.value = next.key.brightness;
      uniforms.fogColor.value.setRGB(...tint(next.background.color)); renderer.setClearColor(0x000000, 0);
      canvas.style.background = next.background.transparent ? 'transparent' : next.background.color;
    },
    setLabels(entries, style) {
      for (const sprite of labels) { sprite.material.map.dispose(); sprite.material.dispose(); groups[1].inner.remove(sprite); }
      labels = entries.map(entry => {
        const texture = new THREE.CanvasTexture(drawLabelCanvas(document.createElement('canvas'), entry.text, {...style, color: entry.color}));
        const sprite = new THREE.Sprite(new THREE.SpriteMaterial({map: texture, depthTest: false, depthWrite: false, sizeAttenuation: false, toneMapped: false, transparent: true}));
        sprite.position.set(...entry.position); sprite.center.set(0.5, style.offset / texture.image.height); groups[1].inner.add(sprite);
        return sprite;
      });
    },
    snapshot() {
      if (settings.background.transparent) return canvas;
      const flat = document.createElement('canvas'); flat.width = canvas.width; flat.height = canvas.height;
      const context = flat.getContext('2d'); context.fillStyle = settings.background.color; context.fillRect(0, 0, flat.width, flat.height); context.drawImage(canvas, 0, 0);
      return flat;
    },
    setSize(width, height, pixelRatio) { renderer.setPixelRatio(pixelRatio); renderer.setSize(width, height, false); },
    render(state) {
      if (!settings) return;
      const [x, y, z, zoom, qx, qy, qz, qw] = state.view;
      camera.position.set(0, 0, state.cameraZ); camera.projectionMatrix.fromArray(state.projection); camera.projectionMatrixInverse.copy(camera.projectionMatrix).invert();
      for (const {outer, inner} of groups) { outer.position.set(0, 0, zoom); outer.quaternion.set(qx, qy, qz, qw); inner.position.set(x, y, z); }
      const height = renderer.getDrawingBufferSize(new THREE.Vector2()).y, {near: n, far: f} = state;
      const fogDistance = depth => n + depth * (f - n) / (state.ortho ? 1 : f);
      uniforms.fogOn.value = settings.fog; uniforms.fogNear.value = fogDistance(state.fogNear); uniforms.fogFar.value = fogDistance(state.fogFar);
      uniforms.projection.value.fromArray(state.projection); uniforms.pixels.value = height; uniforms.ortho.value = state.ortho;
      for (const sprite of labels) { const {width: w, height: h} = sprite.material.map.image, factor = 2 / (state.projection[5] * height); sprite.scale.set(w * factor, h * factor, 1); }
      renderer.autoClear = true; renderer.render(scene, camera); renderer.autoClear = false; renderer.render(labelScene, camera); renderer.autoClear = true;
    },
    dispose() { renderer.dispose(); canvas.remove(); },
  };
}
