#pragma once
// Returns true when no pinning was needed (env unset) or the pin was applied. False = bad value or failed call; the caller exits nonzero.
bool CpuAffinity_ApplyFromEnv();
