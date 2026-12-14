from .cli import main

if __name__ == "__main__":  # guard: the packed engine spawns worker processes
    main()
