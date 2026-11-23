* This is a fork of ParMETIS from before when it was on [GitHub](https://github.com/KarypisLab/METIS).
* The goal is to avoid modifying C code and headers unless necessary, focusing instead on build scripts and configuration files to maintain compatibility with our fork.

* Also there are C header and code fixes we've had to make, so regrettably we have sort of parallel GKlib and METIS to upstream, though we'd rather upstream fix itself.
* We prefer to keep our fork functional and compatible with our projects rather than waiting for upstream to catch up.

## Testing

* Static tests are run by `cmake --workflow default`
* Shared tests are important regardless of platform, executed by `cmake --workflow shared`
