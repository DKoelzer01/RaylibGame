#include "fluid_tilebuf.h"
#include "gpucompute.h"
#include "gpumem.h"
#include "external/glad.h"

namespace {
ComputeBuffer buf;

// glCopyBufferSubData is GL 3.1 (rlCopyShaderBuffer's direct-state call is 4.5)
void Copy(unsigned src, unsigned dst, unsigned from, unsigned to, unsigned size) {
    glBindBuffer(GL_COPY_READ_BUFFER, src);
    glBindBuffer(GL_COPY_WRITE_BUFFER, dst);
    glCopyBufferSubData(GL_COPY_READ_BUFFER, GL_COPY_WRITE_BUFFER, (GLintptr)from, (GLintptr)to, (GLsizeiptr)size);
    glBindBuffer(GL_COPY_READ_BUFFER, 0);
    glBindBuffer(GL_COPY_WRITE_BUFFER, 0);
}
}

bool FluidTileBuffer::Available() { return Compute_Available(); }

void FluidTileBuffer::Grow(unsigned keepBytes, unsigned newBytes, const void* tail) {
    GpuMemTag gm_("water tiles"); // VRAM accounting (#302)
    ComputeBuffer nb;
    nb.create(newBytes);
    if (keepBytes > 0) {
        Copy(buf.id, nb.id, 0, 0, keepBytes);
        buf.destroy();
    }
    buf = nb;
    buf.upload(tail, newBytes - keepBytes, keepBytes);
}

void FluidTileBuffer::Upload(const void* data, unsigned size, unsigned offset) { buf.upload(data, size, offset); }
void FluidTileBuffer::CopyWithin(unsigned from, unsigned to, unsigned size) { Copy(buf.id, buf.id, from, to, size); }
void FluidTileBuffer::Download(void* dest, unsigned size) { buf.download(dest, size); }
void FluidTileBuffer::Destroy() { if (buf.id) buf.destroy(); }
unsigned FluidTileBuffer::Id() { return buf.id; }
