#include "object.h"
#include "gpumem.h"
#include "textobject.h"
#include "gameobject.h"
#include "simclock.h"
#include "waterhf.h"
#include "conjurefield.h"
#include <raymath.h>
#include <rlgl.h>
#include "terrainlayers.h"
#include "terrainarena.h" // (#5241) TexOriginPeriod / WrapTexOrigin
#include <algorithm>
#include <cmath>
#include <cstring>

Object::Object(std::string type,std::string name, Vector3 position, Vector3 rotation, Color color, float scale)
    : type(type), name(name), position(position), rotation(rotation), color(color), scale(scale) {}

Matrix Object::localTransform() const {
    Matrix m = MatrixScale(scale, scale, scale);
    m = MatrixMultiply(m, MatrixRotateXYZ({ DEG2RAD * rotation.x, DEG2RAD * rotation.y, DEG2RAD * rotation.z }));
    return MatrixMultiply(m, MatrixTranslate(position.x, position.y, position.z));
}

void Object::draw(const RenderContext&) {
    // Base objects do not render anything; derived classes implement their own draw logic.
}

void Object::drawDepthOnly(const RenderContext&) {
    // Base objects do not render depth.
}

Object::~Object() {}

bool frustumCullingEnabled = true;

TextObject::TextObject(std::string text, int fontSize)
    : Object("text","text", {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, WHITE, 1.0f), text(text), fontSize(fontSize) {}

TextObject::TextObject(std::string text, Vector3 position, Vector3 rotation, Color color, float scale, int fontSize)
    : Object("text","text", position, rotation, color, scale), text(text), fontSize(fontSize) {}

void TextObject::draw(const RenderContext&) {
    DrawText(text.c_str(), static_cast<int>(position.x), static_cast<int>(position.y), fontSize, color);
}

GameObject::GameObject(std::string type,std::string name, Vector3 position, Vector3 rotation, Color color, float scale)
    : Object(type, name, position, rotation, color, scale) {}

GameObject::GameObject(std::string type, std::string name, Vector3 position, Vector3 rotation, Color color, float scale, Model model)
    : Object(type, name, position, rotation, color, scale), model(model) {}

GameObject::~GameObject() {
    // UnloadModel frees meshes and material map arrays but not shaders/textures (those may be shared).
    if (model.meshCount > 0) {
        UnloadModel(model);
        model = Model{};
    }
}

void GameObject::draw(const RenderContext&) {
    if (!isActive) return;
    if (type == "cube") {
        DrawCube(position, scale, scale, scale, color);
        DrawCubeWires(position, scale, scale, scale, BLACK);
    } else if (type == "sphere") {
        DrawSphere(position, scale, color);
        DrawSphereWires(position, scale, 0, 1, BLACK);
    } else if (model.meshCount > 0) {
        const Matrix m = localTransform();
        for (int i = 0; i < model.meshCount; ++i) {
            DrawMesh(model.meshes[i], model.materials[model.meshMaterial[i]], m);
        }
    }
}

void GameObject::drawDepthOnly(const RenderContext& ctx) {
    if (!isActive || model.meshCount == 0 || !ctx.depthMaterial) return;
    const Matrix m = localTransform();
    for (int i = 0; i < model.meshCount; ++i) {
        DrawMesh(model.meshes[i], *ctx.depthMaterial, m);
    }
}

// ---------------------------------------------------------------------------------------------
// Chunk
// ---------------------------------------------------------------------------------------------

std::vector<Chunk*>& Chunk::waterCached() {
    static std::vector<Chunk*>* list = new std::vector<Chunk*>(); // never destroyed: a chunk may be freed during exit
    return *list;
}

void Chunk::setWaterCache(std::shared_ptr<const ChunkWaterCache> cache) {
    std::vector<Chunk*>& list = waterCached();
    if (cache && !waterCache_) {
        waterCachedAt = list.size();
        list.push_back(this);
    } else if (!cache && waterCache_) {
        Chunk* last = list.back();
        list[waterCachedAt] = last;
        last->waterCachedAt = waterCachedAt;
        list.pop_back();
    }
    waterCache_ = std::move(cache);
}

// Downwards: a removal moves the last entry, which is at or above the cursor or was already visited, so no chunk listed
// when the pass started is missed; chunks added during a pass wait for the next one.
size_t Chunk::sweepWaterCaches(double now, size_t cursor, size_t count) {
    std::vector<Chunk*>& list = waterCached();
    cursor = std::min(cursor, list.size());
    for (; cursor > 0 && count > 0; --count) {
        Chunk* c = list[--cursor];
        if (!c->waterBusy && now - c->waterDrawnAt > 5.0) c->setWaterCache(nullptr);
    }
    return cursor;
}

Chunk::~Chunk() {
    setWaterCache(nullptr);
    wanted->store(0);
    dropStaged();
    releaseMesh();
    if (transFading.vaoId > 0) UnloadMesh(transFading);
}

void Chunk::releaseMesh(bool keepWater) {
    TerrainArena_Free(arena);
    if (mesh.vaoId > 0) {
        UnloadMesh(mesh); // frees GPU buffers and the MemAlloc'd CPU arrays
    } else {
        MemFree(mesh.vertices);
        MemFree(mesh.normals);
        MemFree(mesh.colors);
        MemFree(mesh.indices);
    }
    mesh = Mesh{};
    if (transMesh.vaoId > 0) UnloadMesh(transMesh);
    transMesh = Mesh{};
    Foliage_Release(grass);
    if (keepWater) return;
    if (waterMesh.vaoId > 0) UnloadMesh(waterMesh);
    waterMesh = Mesh{};
}

// Once a chunk mesh is on the GPU, nothing reads its vertex arrays again (drawing goes through the
// VAO; DrawMesh only tests `indices` to pick an indexed draw). Freeing them keeps the terrain from
// holding a second, CPU-side copy of every mesh: around 60 bytes a vertex.
static void DropCpuVertexData(Mesh& m) {
    MemFree(m.vertices);   m.vertices = nullptr;
    MemFree(m.normals);    m.normals = nullptr;
    MemFree(m.colors);     m.colors = nullptr;
    MemFree(m.texcoords);  m.texcoords = nullptr;
    MemFree(m.texcoords2); m.texcoords2 = nullptr;
    MemFree(m.tangents);   m.tangents = nullptr;
}

template <typename T>
static T* CopyToRaylib(const std::vector<T>& v) {
    T* p = (T*)MemAlloc((unsigned int)(v.size() * sizeof(T)));
    memcpy(p, v.data(), v.size() * sizeof(T));
    return p;
}

// The water surface from a build (full or water-only): every fluid surface in this node (may exist without any
// terrain surface: open sea). A vertex's second texcoord is its fluid kind (#360).
void Chunk::uploadWaterInto(Mesh& target, const ChunkMeshData& data, int& handVerts) {
    if (target.vaoId > 0) UnloadMesh(target);
    target = Mesh{};
    handVerts = data.waterPositions.empty() ? 0 : data.waterHandVerts;
    if (data.waterPositions.empty()) return;
    target.vertexCount = (int)(data.waterPositions.size() / 3);
    target.triangleCount = (int)(data.waterIndices.size() / 3);
    target.vertices = CopyToRaylib(data.waterPositions);
    target.normals = CopyToRaylib(data.waterNormals);
    if (!data.waterDepth.empty()) target.texcoords = CopyToRaylib(data.waterDepth);
    if (!data.waterFlow.empty()) target.colors = CopyToRaylib(data.waterFlow); // the current (#361)
    target.indices = CopyToRaylib(data.waterIndices);
    GpuMemTag gmWater_("water"); // VRAM accounting (#302)
    UploadMesh(&target, false);
    if (target.vaoId > 0) DropCpuVertexData(target);
}

void Chunk::uploadWater(const ChunkMeshData& data) {
    uploadWaterInto(waterMesh, data, waterHandVerts);
    waterSeq = data.waterSeq;
}

constexpr unsigned char kPatManaField = 25; // parts.fs pattern id for a mana-field shell (#2581)

// (#2868) A translucent shell's vertex colours (`xyz`: node-local positions): rgb the tint of the conjured field the
// vertex lies on (kind -> colour through the hook registered at startup, Magic_ShellTint), alpha = kPatManaField. Only a
// node reached by fields of two or more kinds looks at each vertex. Pure (no GL).
static void FillTranslucentColours(std::vector<unsigned char>& colors, const float* xyz, int vertexCount, uint64_t planetoidId, const NodeKey& key) {
    const Vector3 o = key.origin();
    const float pad = key.stride(), s = key.size() + 2.0f * pad; // the mesh reaches into the overlap cell
    const auto fields = ConjuredField_InBox(planetoidId, { o.x - pad, o.y - pad, o.z - pad }, { o.x + s, o.y + s, o.z + s });
    std::vector<Color> tints;
    bool mixed = false;
    for (const auto& f : fields) { tints.push_back(ConjuredField_ShellTint(f.kind)); mixed |= f.kind != fields[0].kind; }
    const Color one = tints.empty() ? ConjuredField_ShellTint(-1) : tints[0];
    colors.assign((size_t)vertexCount * 4, 0);
    for (int v = 0; v < vertexCount; ++v) {
        Color c = one;
        if (mixed) c = tints[(size_t)ConjuredField_NearestSurface(fields, { o.x + xyz[v * 3], o.y + xyz[v * 3 + 1], o.z + xyz[v * 3 + 2] })];
        colors[(size_t)v * 4] = c.r; colors[(size_t)v * 4 + 1] = c.g; colors[(size_t)v * 4 + 2] = c.b; colors[(size_t)v * 4 + 3] = kPatManaField;
    }
}

// (#2581) The translucent ground's shell. Its vertex colour carries the parts shader's pattern id for a mana field in
// alpha (parts.fs kPatManaField) and the field's tint (FillTranslucentColours).
void Chunk::uploadTranslucentInto(Mesh& target, const ChunkMeshData& data) {
    if (target.vaoId > 0) UnloadMesh(target);
    target = Mesh{};
    if (data.transIndices.empty()) return;
    target.vertexCount = (int)(data.transPositions.size() / 3);
    target.triangleCount = (int)(data.transIndices.size() / 3);
    target.vertices = CopyToRaylib(data.transPositions);
    target.normals = CopyToRaylib(data.transNormals);
    std::vector<unsigned char> colors;
    FillTranslucentColours(colors, data.transPositions.data(), target.vertexCount, data.planetoidId, data.key);
    target.colors = CopyToRaylib(colors);
    // (#2775) texcoord y = 1 on the ground (parts.vs: fragSun 0): parts.fs mode 2 fades the shell out towards the ground, so
    // its rim (where the mirrored density bends its normals into grazing, fresnel-bright fins) ends softly.
    if (data.transGround.size() == (size_t)target.vertexCount) {
        std::vector<float> uv((size_t)target.vertexCount * 2, 0.0f);
        for (int v = 0; v < target.vertexCount; ++v) uv[(size_t)v * 2 + 1] = data.transGround[v];
        target.texcoords = CopyToRaylib(uv);
    }
    target.indices = CopyToRaylib(data.transIndices);
    GpuMemTag gmTrans_("translucent ground"); // VRAM accounting (#302)
    UploadMesh(&target, false);
    if (target.vaoId > 0) DropCpuVertexData(target);
}

void Chunk::uploadTranslucent(const ChunkMeshData& data) {
    uploadTranslucentInto(transMesh, data);
}

void Chunk::dropStaged() {
    TerrainArena_Free(stagedArena);
    stagedArena = ArenaAlloc{};
    if (stagedMesh.vaoId > 0) UnloadMesh(stagedMesh);
    if (stagedWater.vaoId > 0) UnloadMesh(stagedWater);
    if (stagedTrans.vaoId > 0) UnloadMesh(stagedTrans);
    stagedMesh = Mesh{}; stagedWater = Mesh{}; stagedTrans = Mesh{};
    Foliage_Release(stagedGrass); // Foliage_Release resets stagedGrass itself
    hasStaged = false;
    stagedHasTrans = false;
    stagedHasSurface = false;
    stagedWaterCache.reset();
}

bool Chunk::stageMesh(const ChunkMeshData& data) {
    dropStaged();
    stagedHasSurface = !data.positions.empty();
    if (stagedHasSurface) {
        if (TerrainArena_Available()) {
            stagedArena = TerrainArena_Upload(data);
            if (!stagedArena.valid()) return false; // arena full: nothing staged yet
        } else {
            stagedMesh.vertexCount = (int)(data.positions.size() / 3);
            stagedMesh.triangleCount = (int)(data.indices.size() / 3);
            stagedMesh.vertices = CopyToRaylib(data.positions);
            stagedMesh.normals = CopyToRaylib(data.normals);
            stagedMesh.colors = CopyToRaylib(data.colors);
            if (!data.texcoords.empty()) stagedMesh.texcoords = CopyToRaylib(data.texcoords);
            if (!data.texcoords2.empty()) stagedMesh.texcoords2 = CopyToRaylib(data.texcoords2);
            if (!data.tangents.empty()) stagedMesh.tangents = CopyToRaylib(data.tangents);
            stagedMesh.indices = CopyToRaylib(data.indices);
            GpuMemTag gm147_("terrain chunks"); // VRAM accounting (#302)
            UploadMesh(&stagedMesh, false);
            if (stagedMesh.vaoId > 0) DropCpuVertexData(stagedMesh);
        }
    }
    stagedWaterSeq = data.waterSeq;
    stagedWaterHandVerts = data.waterHandVerts;
    stagedEditRev = data.editRev;
    stagedVersion = data.version;
    stagedWaterCache = data.waterCache;
    uploadWaterInto(stagedWater, data, stagedWaterHandVerts); // always, even if older: commit re-tests
    stagedHasTrans = !data.transIndices.empty();
    if (stagedHasTrans) uploadTranslucentInto(stagedTrans, data);
    Foliage_Upload(stagedGrass, data.grass);
    hasStaged = true;
    return true;
}

void Chunk::commitStaged() {
    if (!hasStaged) return;
    const bool keepWater = stagedWaterSeq < waterSeq;
    // (#2775) A field gone from this node (expired): its shell dissolves instead of vanishing in one frame.
    if (transMesh.vaoId > 0 && !stagedHasTrans) {
        if (transFading.vaoId > 0) UnloadMesh(transFading);
        transFading = transMesh;
        transFadeT0 = SimTime(); // (#2840) game time: a headless run steps faster than the wall clock
        transMesh = Mesh{};
    }
    // (#4869) The arena slot (or own mesh) changes below, on several return paths: the body's flat record follows.
    struct SyncRec {
        Chunk& c;
        ~SyncRec() {
            Planetoid* p = static_cast<Planetoid*>(c.parent);
            const size_t i = (size_t)c.drawIndex;
            if (p && i < p->drawRecs.size() && i < p->drawList.size() && p->drawList[i] == &c) p->drawRecs[i] = c.drawRec();
        }
    } syncRec{ *this };
    releaseMesh(keepWater);
    setWaterCache(stagedWaterCache);
    if (keepWater) { waterDirty = true; waterMag = 255; waterDirtySince = GetTime(); }
    else {
        waterMesh = stagedWater; stagedWater = Mesh{}; // raylib Mesh move is a copy: clear the staged copy
        waterSeq = stagedWaterSeq;
        waterHandVerts = stagedWaterHandVerts;
    }
    grass = stagedGrass; stagedGrass = FoliageGpu{}; // same for FoliageGpu: clear the staged copy
    transMesh = stagedTrans; stagedTrans = Mesh{};
    if (stagedHasSurface) {
        const bool hadArena = stagedArena.valid();
        arena = stagedArena; stagedArena = ArenaAlloc{};
        if (!hadArena) { mesh = stagedMesh; stagedMesh = Mesh{}; }
    }
    ready = true;
    drawnVersion = stagedVersion;
    hasStaged = false;
    stagedHasTrans = false;
    stagedHasSurface = false;
    stagedWaterCache.reset();
}

void Chunk::setMesh(const ChunkMeshData& data) {
    if (stageMesh(data)) { commitStaged(); return; }
    dropStaged();
    // Fallback (stageMesh failed, e.g. arena full): the original body, verbatim.
    ready = true;
    // Water a water-only rebuild meshed from a newer snapshot stays (this build saw older water); it is redrawn
    // against the new terrain soon (waterDirty).
    const bool keepWater = data.waterSeq < waterSeq;
    // (#2775) A field gone from this node (expired): its shell dissolves instead of vanishing in one frame. (A node keeping
    // some field swaps shells at once: two shells blended over each other would flash brighter.)
    if (transMesh.vaoId > 0 && data.transIndices.empty()) {
        if (transFading.vaoId > 0) UnloadMesh(transFading);
        transFading = transMesh;
        transFadeT0 = SimTime(); // (#2840) game time: a headless run steps faster than the wall clock
        transMesh = Mesh{};
    }
    // (#4869) The arena slot (or own mesh) changes below, on several return paths: the body's flat record follows.
    struct SyncRec {
        Chunk& c;
        ~SyncRec() {
            Planetoid* p = static_cast<Planetoid*>(c.parent);
            const size_t i = (size_t)c.drawIndex;
            if (p && i < p->drawRecs.size() && i < p->drawList.size() && p->drawList[i] == &c) p->drawRecs[i] = c.drawRec();
        }
    } syncRec{ *this };
    releaseMesh(keepWater);
    setWaterCache(data.waterCache);
    // A change it must show (the kept water is cut by the old terrain): not held back by the coarse nodes' gate (#381 review).
    if (keepWater) { waterDirty = true; waterMag = 255; waterDirtySince = GetTime(); }
    else uploadWater(data);
    Foliage_Upload(grass, data.grass);
    uploadTranslucent(data); // (a field floating in the air has no opaque surface beside it)
    if (data.positions.empty()) return; // node has no terrain surface
    if (TerrainArena_Available()) { arena = TerrainArena_Upload(data); return; } // shared buffers, one draw per pass
    mesh.vertexCount = (int)(data.positions.size() / 3);
    mesh.triangleCount = (int)(data.indices.size() / 3);
    mesh.vertices = CopyToRaylib(data.positions);
    mesh.normals = CopyToRaylib(data.normals);
    mesh.colors = CopyToRaylib(data.colors);
    if (!data.texcoords.empty()) mesh.texcoords = CopyToRaylib(data.texcoords);    // material weights 4-5
    if (!data.texcoords2.empty()) mesh.texcoords2 = CopyToRaylib(data.texcoords2); // material weights 6-7
    if (!data.tangents.empty()) mesh.tangents = CopyToRaylib(data.tangents);       // w: sky exposure
    mesh.indices = CopyToRaylib(data.indices);
    GpuMemTag gm147_("terrain chunks"); // VRAM accounting (#302)
    UploadMesh(&mesh, false);
    if (mesh.vaoId > 0) DropCpuVertexData(mesh);
}

bool Chunk::visible(const RenderContext& ctx, const Matrix& model) const {
    if (!ctx.frustum || !frustumCullingEnabled) return true;
    const float h = key.size() * 0.5f * (CHUNK_SIZE + 1.0f) / CHUNK_SIZE; // includes the overlap cell
    const Vector3 centre = Vector3Transform({ h, h, h }, model);
    // Bounding sphere of the chunk cube; account for the parent's scale.
    const float s = Vector3Length({ model.m0, model.m1, model.m2 });
    return ctx.frustum->sphereVisible(centre, h * 1.7320508f * s);
}

// raylib allocates MAX_MATERIAL_MAPS (config.h, default 12) maps per Material; not exported by raylib.h.
static constexpr int kMaterialMaps = 12;

ChunkBatch::ChunkBatch(const Material& m, const TextureArray* arr, int arrLoc) : material(m), layers(arr && arr->id ? arr : nullptr) {
    view = rlGetMatrixModelview();
    projection = rlGetMatrixProjection();
    viewProjection = MatrixMultiply(view, projection);
    const int* locs = material.shader.locs;
    rlEnableShader(material.shader.id);
    if (locs[SHADER_LOC_COLOR_DIFFUSE] != -1) {
        const Color c = material.maps[MATERIAL_MAP_DIFFUSE].color;
        const float v[4] = { c.r / 255.0f, c.g / 255.0f, c.b / 255.0f, c.a / 255.0f };
        rlSetUniform(locs[SHADER_LOC_COLOR_DIFFUSE], v, SHADER_UNIFORM_VEC4, 1);
    }
    if (locs[SHADER_LOC_MATRIX_VIEW] != -1) rlSetUniformMatrix(locs[SHADER_LOC_MATRIX_VIEW], view);
    if (locs[SHADER_LOC_MATRIX_PROJECTION] != -1) rlSetUniformMatrix(locs[SHADER_LOC_MATRIX_PROJECTION], projection);
    for (int i = 0; i < kMaterialMaps; i++) {
        if (material.maps[i].texture.id == 0) continue;
        rlActiveTextureSlot(i);
        if (i == MATERIAL_MAP_IRRADIANCE || i == MATERIAL_MAP_PREFILTER || i == MATERIAL_MAP_CUBEMAP) rlEnableTextureCubemap(material.maps[i].texture.id);
        else rlEnableTexture(material.maps[i].texture.id);
        rlSetUniform(locs[SHADER_LOC_MAP_DIFFUSE + i], &i, SHADER_UNIFORM_INT, 1);
    }
    if (layers) {
        BindTextureArray(kLayersUnit, *layers);
        const int unit = kLayersUnit;
        if (arrLoc >= 0) rlSetUniform(arrLoc, &unit, SHADER_UNIFORM_INT, 1);
    }
}

ChunkBatch::~ChunkBatch() {
    if (layers) UnbindTextureArray(kLayersUnit);
    for (int i = 0; i < kMaterialMaps; i++) {
        if (material.maps[i].texture.id == 0) continue;
        rlActiveTextureSlot(i);
        if (i == MATERIAL_MAP_IRRADIANCE || i == MATERIAL_MAP_PREFILTER || i == MATERIAL_MAP_CUBEMAP) rlDisableTextureCubemap();
        else rlDisableTexture();
    }
    rlDisableVertexArray();
    rlDisableVertexBuffer();
    rlDisableVertexBufferElement();
    rlDisableShader();
    rlSetMatrixModelview(view);
    rlSetMatrixProjection(projection);
}

void ChunkBatch::setUniform(int loc, const void* value, int uniformType) {
    if (loc >= 0) rlSetUniform(loc, value, uniformType, 1);
}

void ChunkBatch::rebind() { rlEnableShader(material.shader.id); }

void ChunkBatch::draw(const Mesh& mesh, const Matrix& model) {
    const int* locs = material.shader.locs;
    if (locs[SHADER_LOC_MATRIX_MODEL] != -1) rlSetUniformMatrix(locs[SHADER_LOC_MATRIX_MODEL], model);
    if (locs[SHADER_LOC_MATRIX_MVP] != -1) rlSetUniformMatrix(locs[SHADER_LOC_MATRIX_MVP], MatrixMultiply(model, viewProjection));
    if (!rlEnableVertexArray(mesh.vaoId)) return; // chunk meshes are always uploaded with a VAO
    if (mesh.indices != nullptr) rlDrawVertexArrayElements(0, mesh.triangleCount * 3, 0);
    else rlDrawVertexArray(0, mesh.vertexCount);
}

void ChunkBatch::drawPart(const Mesh& mesh, const Matrix& model, int first, int count) {
    const int* locs = material.shader.locs;
    if (locs[SHADER_LOC_MATRIX_MODEL] != -1) rlSetUniformMatrix(locs[SHADER_LOC_MATRIX_MODEL], model);
    if (locs[SHADER_LOC_MATRIX_MVP] != -1) rlSetUniformMatrix(locs[SHADER_LOC_MATRIX_MVP], MatrixMultiply(model, viewProjection));
    if (rlEnableVertexArray(mesh.vaoId)) rlDrawVertexArray(first, count);
}

void Chunk::drawChunk(const RenderContext& ctx, const Matrix& m) {
    if (!isActive || !hasMesh() || !ctx.terrainMaterial) return;
    if (!visible(ctx, m)) return;
    // Per-chunk uniforms. Both stay small far from a body's centre: the texturing origin is the
    // chunk origin wrapped to the long period (#5241, computed in double, so neighbouring chunks still
    // line up; lighting.vs folds it back to the texture repeat for fragTexPos), and the clip bound is
    // relative to the chunk.
    const Vector3 o = key.origin();
    const double period = TexOriginPeriod(ctx.texScale);
    const Vector3 texOrigin = { (float)WrapTexOrigin(o.x, period), (float)WrapTexOrigin(o.y, period), (float)WrapTexOrigin(o.z, period) };
    const Vector3 clip = { clipMax.x - o.x, clipMax.y - o.y, clipMax.z - o.z }; // 1e30 stays "no clip"
    if (arena.valid()) {
        return; // arena chunks are queued and drawn by their body (Planetoid::draw), never one at a time
    } else if (ctx.batch) {
        ctx.batch->setUniform(ctx.chunkOriginLoc, &texOrigin, SHADER_UNIFORM_VEC3);
        ctx.batch->setUniform(ctx.chunkClipLoc, &clip, SHADER_UNIFORM_VEC3);
        ctx.batch->draw(mesh, m);
    } else {
        // DrawMesh draws immediately, so per-draw uniforms set just before it are safe.
        if (ctx.chunkOriginLoc >= 0) SetShaderValue(ctx.terrainMaterial->shader, ctx.chunkOriginLoc, &texOrigin, SHADER_UNIFORM_VEC3);
        if (ctx.chunkClipLoc >= 0) SetShaderValue(ctx.terrainMaterial->shader, ctx.chunkClipLoc, &clip, SHADER_UNIFORM_VEC3);
        DrawMesh(mesh, *ctx.terrainMaterial, m);
    }
    if (ctx.drawCalls) (*ctx.drawCalls)++;
}

DrawRec Chunk::drawRec() const {
    DrawRec r;
    r.half = key.size() * 0.5f;
    r.mid = Vector3AddValue(key.origin(), r.half);
    r.clip = clipLocal();
    r.slot = arena.valid() ? arena.slot : -1;
    r.fadeT0 = fadeT0;
    r.fadeOut = fadeOut;
    r.active = isActive;
    r.ownMesh = mesh.vaoId > 0;
    return r;
}

void Planetoid::syncDrawRecs() {
    drawRecs.resize(drawList.size());
    for (size_t i = 0; i < drawList.size(); ++i) { drawList[i]->drawIndex = (int)i; drawRecs[i] = drawList[i]->drawRec(); }
}

float Chunk::LodFade(double fadeT0, bool fadeOut, double now) {
    if (fadeT0 < 0.0) return 0.0f;
    const float t = (float)((now - fadeT0) / kLodFadeSeconds);
    if (t >= 1.0f) return fadeOut ? -0.9999f : 0.0f; // done: an outgoing node is gone (until the list drops it), a new one whole
    const float s = std::clamp(t, 0.001f, 0.999f);
    return fadeOut ? -s : s;
}

bool Chunk::drawWater(const RenderContext& ctx, const Matrix& m, int pass) {
    if (!isActive || waterMesh.vaoId == 0 || !ctx.batch) return false;
    if (!visible(ctx, m)) return false;
    // (#3453) The flagged top surface is the height surface's inside its range: every tile touching this chunk is drawn when the
    // chunk's farthest point is within it (a tile reaches 3.5 m past the chunk's, and the range counts to the tile's centre).
    // A chunk beyond it, or without flags, draws all of its water as before.
    int mode = 0;
    if (pass > 0) mode = 2;
    else if (ctx.waterHandOver && waterHandVerts > 0) {
        const float h = key.size() * 0.5f;
        const Vector3 centre = Vector3Transform({ h, h, h }, m);
        const float reach = Vector3Distance(centre, Vector3Transform({ 0, 0, 0 }, m));
        if (Vector3Distance(centre, ctx.cameraPos) + reach <= WaterHF::HandOverRange()) mode = 1;
    }
    if (pass > 0 && waterHandVerts == 0) return false;
    ctx.batch->setUniform(ctx.waterHandLoc, &mode, SHADER_UNIFORM_INT);
    // Same per-chunk uniforms as the terrain (wrapped texturing origin for ripples, overlap clip).
    const Vector3 o = key.origin();
    const double period = 1.0 / std::max(ctx.texScale, 1e-6f);
    auto wrap = [period](float v) { return (float)(fmod(fmod((double)v, period) + period, period)); };
    const Vector3 texOrigin = { wrap(o.x), wrap(o.y), wrap(o.z) };
    // Same overlap clip as the terrain (the water is opaque, so overlapping copies do not show).
    const Vector3 clip = { clipMax.x - o.x, clipMax.y - o.y, clipMax.z - o.z };
    ctx.batch->setUniform(ctx.waterTexOriginLoc, &texOrigin, SHADER_UNIFORM_VEC3);
    ctx.batch->setUniform(ctx.waterClipLoc, &clip, SHADER_UNIFORM_VEC3);
    ctx.batch->draw(waterMesh, m);
    return mode == 1;
}

void Chunk::drawChunkDepth(const RenderContext& ctx, const Matrix& m) {
    if (!isActive || !hasMesh() || !ctx.depthMaterial) return;
    if (!visible(ctx, m)) return;
    if (arena.valid()) return; // queued and drawn by the body (Planetoid::drawDepthOnly)
    if (ctx.batch) ctx.batch->draw(mesh, m);
    else DrawMesh(mesh, *ctx.depthMaterial, m);
}

void Chunk::drawGrass(const RenderContext& ctx, const Matrix& m) {
    if (!isActive || !grass.vbo || !ctx.grassShader) return;
    // Only near chunks: grass is gone (faded) by kGrassDrawDistance.
    const float h = key.size() * 0.5f;
    const Vector3 centre = Vector3Transform({ h, h, h }, m);
    if (Vector3Distance(centre, ctx.cameraPos) > kGrassDrawDistance + h * 1.7320508f) return;
    if (!visible(ctx, m)) return;
    Foliage_Draw(grass, *ctx.grassShader, ctx.grassModelLoc, m);
    if (ctx.drawCalls) ++*ctx.drawCalls;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include <memory>
// (#4869) The flat records follow drawList's order and each chunk's state.
TEST(DrawRecs, MirrorTheDrawListInOrder) {
    auto body = std::make_unique<Planetoid>("unit", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0, 0, 0 }, 1.0f, 44u, 60000.0f);
    Chunk a, b;
    a.key = { 0, 1, -2, 3 };
    b.key = { 2, -1, 0, 1 };
    a.arena.slot = 7; a.arena.iCount = 3;
    b.clipMax = { b.key.origin().x + 5.0f, 1e30f, 1e30f };
    b.fadeT0 = 10.0; b.fadeOut = true;
    body->drawList = { &b, &a };
    body->syncDrawRecs();
    ASSERT_EQ(body->drawRecs.size(), 2u);
    const DrawRec &rb = body->drawRecs[0], &ra = body->drawRecs[1];
    EXPECT_EQ(b.drawIndex, 0);
    EXPECT_EQ(a.drawIndex, 1);
    EXPECT_EQ(ra.slot, 7);
    EXPECT_EQ(rb.slot, -1);
    EXPECT_EQ(rb.half, b.key.size() * 0.5f);
    EXPECT_EQ(rb.mid.x, b.key.origin().x + rb.half);
    EXPECT_EQ(rb.mid.z, b.key.origin().z + rb.half);
    EXPECT_EQ(rb.clip.x, b.clipLocal().x);
    EXPECT_EQ(rb.clip.y, b.clipLocal().y);
    EXPECT_TRUE(rb.fadeOut);
    EXPECT_EQ(Chunk::LodFade(rb.fadeT0, rb.fadeOut, 10.1), b.lodFade(10.1));
    EXPECT_LT(b.lodFade(10.1), 0.0f);
    body->drawList.clear();
    body->syncDrawRecs();
    EXPECT_TRUE(body->drawRecs.empty());
    a.arena = {}; // never allocated: nothing to free
}

static Color TestShellTint(int kind) { return { (unsigned char)(100 + kind), 7, 9, 255 }; }
TEST(TranslucentShell, EachVertexTakesTheTintOfTheFieldItLiesOn) {
    ConjuredField_Clear();
    ConjuredField_SetShellTint(&TestShellTint);
    auto body = std::make_unique<Planetoid>("unit", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0, 0, 0 }, 1.0f, 44u, 60000.0f);
    body->netId = 444444;
    const NodeKey key{ 0, 1, 0, 0 }; // origin x = one node along
    const float x = key.origin().x;
    ConjuredField_Conjure(*body, Vector3{ x + 1.0f, 1.0f, 1.0f }, 1.0f, 5.0, 0.0, 4);
    const float verts[] = { 2.0f, 1.0f, 1.0f, 5.0f, 1.0f, 1.0f }; // node-local: on the first field, on the second
    std::vector<unsigned char> colors;
    FillTranslucentColours(colors, verts, 2, body->id, key); // one field: the whole shell its tint
    ASSERT_EQ(colors.size(), 8u);
    EXPECT_EQ(colors[0], 104); EXPECT_EQ(colors[1], 7); EXPECT_EQ(colors[2], 9); EXPECT_EQ(colors[3], 25); // 25 = kPatManaField
    EXPECT_EQ(colors[4], 104);
    ConjuredField_Conjure(*body, Vector3{ x + 6.0f, 1.0f, 1.0f }, 1.0f, 5.0, 0.0, 5); // a second kind in the same node
    FillTranslucentColours(colors, verts, 2, body->id, key);
    EXPECT_EQ(colors[0], 104);
    EXPECT_EQ(colors[4], 105); EXPECT_EQ(colors[7], 25);
    ConjuredField_SetShellTint(nullptr);
    ConjuredField_Clear();
}

// (#4867) The water-cache sweep walks only the chunks that hold one.
TEST(WaterCacheSweep, DropsOnlyUndrawnIdleCachesInOnePassOfSlices) {
    const size_t before = Chunk::waterCachedCount();
    std::vector<std::unique_ptr<Chunk>> chunks;
    for (int i = 0; i < 40; ++i) {
        chunks.push_back(std::make_unique<Chunk>());
        chunks[i]->setWaterCache(std::make_shared<ChunkWaterCache>());
        chunks[i]->waterDrawnAt = i % 4 == 0 ? 99.0 : 0.0; // drawn 1 s ago : long ago
        chunks[i]->waterBusy = i % 4 == 1;
    }
    chunks[0]->setWaterCache(std::make_shared<ChunkWaterCache>()); // a replaced cache is listed once
    chunks.push_back(std::make_unique<Chunk>());                  // never had one: not listed
    ASSERT_EQ(Chunk::waterCachedCount(), before + 40);
    size_t cursor = Chunk::waterCachedCount();
    while (cursor > 0) cursor = Chunk::sweepWaterCaches(100.0, cursor, 3);
    for (int i = 0; i < 40; ++i) EXPECT_EQ(chunks[i]->waterCache() != nullptr, i % 4 < 2) << i;
    EXPECT_EQ(Chunk::waterCachedCount(), before + 20);
    chunks.clear(); // a freed chunk leaves the list
    EXPECT_EQ(Chunk::waterCachedCount(), before);
}

TEST(WaterCacheSweep, ChunksFreedBetweenSlicesDoNotHideTheRest) {
    const size_t before = Chunk::waterCachedCount();
    std::vector<std::unique_ptr<Chunk>> chunks;
    for (int i = 0; i < 20; ++i) {
        chunks.push_back(std::make_unique<Chunk>());
        chunks[i]->setWaterCache(std::make_shared<ChunkWaterCache>());
    }
    size_t cursor = Chunk::sweepWaterCaches(100.0, Chunk::waterCachedCount(), 5);
    chunks[2].reset(); // one still to visit
    chunks[7].reset();
    while (cursor > 0) cursor = Chunk::sweepWaterCaches(100.0, cursor, 5);
    EXPECT_EQ(Chunk::waterCachedCount(), before);
}
#endif
