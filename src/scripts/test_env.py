#!/usr/bin/python
# python scripts/test_env.py
'''
verify optional heavy dependencies (torch, pdbfixer, openmm, pyrosetta);
each section is independent so a partial environment does not abort the rest
'''

def main():
    #############
    try:
        import torch
        print("Torch:", torch.__version__)
        print("CUDA version:", torch.version.cuda)
        print("CUDA available:", torch.cuda.is_available())
        if torch.cuda.is_available():
            print("GPU:", torch.cuda.get_device_name(0))
    except ImportError as e:
        print("torch not available:", e)

    #############
    try:
        import pdbfixer
        print("\n\nPdbfixer version:", getattr(pdbfixer, "__version__", "unknown"))
    except ImportError as e:
        print("\n\npdbfixer not available:", e)

    #############
    try:
        from openmm import version, Platform
        print("\n\nOpenMM version:", version.version)
        print("Available platforms:")
        for i in range(Platform.getNumPlatforms()):
            platform = Platform.getPlatform(i)
            print(f"  {i}: {platform.getName()}")
        try:
            Platform.getPlatformByName("CUDA")
            print("\n✓ CUDA platform is available")
        except Exception as e:
            print("\n✗ CUDA platform is NOT available")
            print(e)
    except ImportError as e:
        print("\n\nopenmm not available:", e)

    #############
    try:
        import pyrosetta
        pyrosetta.init("-mute all")
        print('\n\nPyRosetta version:', pyrosetta.version())
    except ImportError as e:
        print('\n\npyrosetta not available:', e)


if __name__ == "__main__":
    main()