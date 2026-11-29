#pragma once
// Art models in the game (#2452, #2454): installs the hooks that draw a .glb in place of a code model when
// resources/data/models.txt maps the object to one and the file has loaded (artregistry.h); else nothing changes.
class Scene;

// Once, after the world exists: sets Scene::onSubmitModels (polls the registry and submits every object that has a
// model) and the plots' gPartArtModel (a part type drawn by a model leaves the plot's static mesh).
void ArtGame_Install(Scene& world);
