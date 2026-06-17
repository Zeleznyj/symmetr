# Symmetr Architecture Diagram

## Overview
Symmetr is a Python package for determining symmetry properties of magnetic and nonmagnetic crystals. It uses group theory and tensor analysis to determine the allowed form of physical response functions and magnetic Hamiltonians based on crystal symmetry.

## System Architecture

```
┌─────────────────────────────────────────────────────────────────────────────┐
│                              USER INTERFACE                                   │
├─────────────────────────────────────────────────────────────────────────────┤
│                                                                              │
│  ┌──────────────┐         ┌──────────────┐         ┌──────────────┐        │
│  │ Command Line │         │ Python API   │         │  Examples    │        │
│  │  (exec/      │         │  (import     │         │  (examples/) │        │
│  │   symmetr)   │         │   symmetr)   │         │              │        │
│  └──────┬───────┘         └──────┬───────┘         └──────────────┘        │
│         │                       │                                               │
│         └───────────┬───────────┘                                               │
│                     │                                                           │
│                     ▼                                                           │
└─────────────────────┼───────────────────────────────────────────────────────────┘
                      │
                      ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│                         INPUT PARSING LAYER                                    │
├─────────────────────────────────────────────────────────────────────────────┤
│                                                                              │
│  ┌──────────────────────────────────────────────────────────────────────┐   │
│  │                        input.py                                       │   │
│  │  • Parses command-line arguments (argparse)                           │   │
│  │  • Validates input options                                            │   │
│  │  • Supports three input types:                                        │   │
│    - Findsym input file (-f)                                              │   │
│    - MAGNDATA structure ID (--magndata)                                   │   │
│    - Group name (-g)                                                      │   │
│  │  • Creates symmetr input files from MAGNDATA                           │   │
│  └──────────────────────────────────────────────────────────────────────┘   │
│                                                                              │
└─────────────────────┼───────────────────────────────────────────────────────────┘
                      │
                      ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│                      EXTERNAL SYMMETRY ENGINE                                │
├─────────────────────────────────────────────────────────────────────────────┤
│                                                                              │
│  ┌──────────────────────────────────────────────────────────────────────┐   │
│  │                        findsym (C program)                           │   │
│  │  • Determines space group symmetry                                   │   │
│  │  • Generates symmetry operations                                     │   │
│  │  • Handles magnetic and nonmagnetic structures                       │   │
│  └──────────────────────────────────────────────────────────────────────┘   │
│                                                                              │
│  ┌──────────────────────────────────────────────────────────────────────┐   │
│  │                        fslib.py                                       │   │
│  │  • Interface to findsym                                              │   │
│  │  • Runs findsym subprocess                                           │   │
│  │  • Parses findsym output                                             │   │
│  │  • Extracts symmetry operations and atomic positions                  │   │
│  └──────────────────────────────────────────────────────────────────────┘   │
│                                                                              │
└─────────────────────┼───────────────────────────────────────────────────────────┘
                      │
                      ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│                    SYMMETRY TRANSFORMATION LAYER                              │
├─────────────────────────────────────────────────────────────────────────────┤
│                                                                              │
│  ┌──────────────────────────────────────────────────────────────────────┐   │
│  │                        symT.py                                        │   │
│  │  • Converts findsym output to Symmetry objects                        │   │
│  │  • Handles coordinate basis transformations:                          │   │
│    - Input basis (i)                                                      │   │
│    - Conventional crystallographic basis (abc)                             │   │
│    - Cartesian basis (cart)                                               │   │
│  │  • Computes transformation matrices (T)                               │   │
│  │  • Generates symmetry operations for:                                  │   │
│    - Magnetic systems (get_syms)                                         │   │
│    - Nonmagnetic systems (get_syms_nonmag)                               │   │
│    - Without spin-orbit coupling (get_syms_noso)                          │   │
│  │  • Computes metric tensors for basis transformations                  │   │
│  └──────────────────────────────────────────────────────────────────────┘   │
│                                                                              │
│  ┌──────────────────────────────────────────────────────────────────────┐   │
│  │                        symmetry.py                                   │   │
│  │  • Symmetry class: represents symmetry operations                      │   │
│  │  • Stores: R (space), Rs (spin), has_T (time reversal)                │   │
│  │  • Handles coordinate transformations                                 │   │
│  │  • Supports custom transformation matrices for different operators     │   │
│  └──────────────────────────────────────────────────────────────────────┘   │
│                                                                              │
└─────────────────────┼───────────────────────────────────────────────────────────┘
                      │
                      ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│                         MAIN ORCHESTRATION                                   │
├─────────────────────────────────────────────────────────────────────────────┤
│                                                                              │
│  ┌──────────────────────────────────────────────────────────────────────┐   │
│  │                        funcs_main.py                                  │   │
│  │  • Main entry point for both modes                                    │   │
│  │  • Two primary functions:                                             │   │
│    - sym_res(): Response function mode                                   │   │
│    - sym_mham(): Magnetic Hamiltonian mode                               │   │
│  │  • Handles:                                                            │   │
│    - Tensor creation and transformation                                  │   │
│    - Onsager relations                                                    │   │
│    - Index symmetrization                                                  │   │
│    - Equivalent configurations                                             │   │
│  └──────────────────────────────────────────────────────────────────────┘   │
│                                                                              │
└─────────────────────┼───────────────────────────────────────────────────────────┘
                      │
          ┌───────────┴───────────┐
          │                       │
          ▼                       ▼
┌─────────────────────┐  ┌─────────────────────┐
│   MODE: res          │  │   MODE: mham         │
│ (Response Functions) │  │ (Magnetic Hamiltonian)│
└──────────┬──────────┘  └──────────┬──────────┘
           │                       │
           ▼                       ▼
┌─────────────────────┐  ┌─────────────────────┐
│   tensors.py        │  │   mham.py           │
│   • Tensor class    │  │   • Magnetic       │
│   • Symbolic/       │  │     Hamiltonian     │
│     numerical       │  │     tensors        │
│   • Transformation  │  │   • Site            │
│     rules           │  │     permutations    │
│   • Index handling  │  │   • Equivalent      │
└──────────┬──────────┘  │     sites           │
           │            └──────────┬──────────┘
           │                       │
           └───────────┬───────────┘
                       │
                       ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│                      SYMMETRIZATION ENGINE                                    │
├─────────────────────────────────────────────────────────────────────────────┤
│                                                                              │
│  ┌──────────────────────────────────────────────────────────────────────┐   │
│  │                        symmetrize.py                                  │   │
│  │  • Core symmetrization algorithm                                      │   │
│  │  • Applies symmetry constraints to tensors                           │   │
│  │  • Methods:                                                           │   │
│    - symmetrize_res(): Response tensors                                   │   │
│    - symmetrize(): General tensors                                        │   │
│    - symmetrize_sym_inds(): Index symmetrization                          │   │
│    - symmetrize_same_op(): Onsager relations                              │   │
│  │  • Uses linear algebra (LU, QR, SVD)                                  │   │
│  │  • Supports symbolic and numerical modes                              │   │
│  └──────────────────────────────────────────────────────────────────────┘   │
│                                                                              │
└─────────────────────┼───────────────────────────────────────────────────────────┘
                      │
                      ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│                    SPECIALIZED FEATURES                                      │
├─────────────────────────────────────────────────────────────────────────────┤
│                                                                              │
│  ┌──────────────────┐  ┌──────────────────┐  ┌──────────────────┐           │
│  │   noso.py        │  │   find_eq.py     │  │   groups.py      │           │
│  │   • Symmetry     │  │   • Equivalent   │  │   • Group        │           │
│  │     without      │  │     magnetic     │  │     theory       │           │
│  │     spin-orbit   │  │     configs      │  │   • Point groups │           │
│  │     coupling     │  │   • Configuration │  │   • Space groups │           │
│  │                  │  │     relations    │  │                  │           │
│  └──────────────────┘  └──────────────────┘  └──────────────────┘           │
│                                                                              │
│  ┌──────────────────┐  ┌──────────────────┐  ┌──────────────────┐           │
│  │   magndata.py    │  │   hsnf/          │  │   rename.py      │           │
│  │   • MAGNDATA     │  │   • Hermite      │  │   • Tensor       │           │
│  │     database     │  │     Smith Normal │  │     component    │           │
│  │   • Structure    │  │     Form         │  │     renaming     │           │
│  │     download     │  │   • Lattice      │  │                  │           │
│  │                  │  │     operations   │  │                  │           │
│  └──────────────────┘  └──────────────────┘  └──────────────────┘           │
│                                                                              │
└─────────────────────┼───────────────────────────────────────────────────────────┘
                      │
                      ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│                         OUTPUT LAYER                                         │
├─────────────────────────────────────────────────────────────────────────────┤
│                                                                              │
│  • Pretty-printed tensors (prettytable)                                      │
│  • LaTeX format output                                                      │
│  • Numerical matrices                                                       │
│  • Equivalent configurations                                                │
│  • Debug output (optional)                                                   │
│                                                                              │
└─────────────────────────────────────────────────────────────────────────────┘
```

## Data Flow Diagram

```
USER INPUT
    │
    ├─ Findsym input file (.in)
    ├─ MAGNDATA structure ID
    └─ Group name
    │
    ▼
INPUT PARSING (input.py)
    │
    ├─ Parse arguments
    ├─ Validate options
    ├─ Download from MAGNDATA (if needed)
    └─ Create symmetr input
    │
    ▼
FINDSYM EXECUTION (fslib.py → findsym)
    │
    ├─ Run findsym C program
    ├─ Parse output
    └─ Extract symmetry operations
    │
    ▼
SYMMETRY PROCESSING (symT.py)
    │
    ├─ Convert to Symmetry objects
    ├─ Apply basis transformations
    ├─ Compute transformation matrices
    └─ Generate operator-specific transformations
    │
    ▼
TENSOR CREATION (tensors.py)
    │
    ├─ Create tensor with appropriate rank
    ├─ Define transformation rules
    ├─ Set metric (if needed)
    └─ Initialize symbolic components
    │
    ▼
SYMMETRIZATION (symmetrize.py)
    │
    ├─ Apply symmetry constraints
    ├─ Solve linear system
    ├─ Apply Onsager relations (if applicable)
    ├─ Symmetrize indices (if specified)
    └─ Round to numerical precision
    │
    ▼
POST-PROCESSING (funcs_main.py)
    │
    ├─ Transform to user basis (if needed)
    ├─ Convert to numerical form (if requested)
    ├─ Find equivalent configurations (if requested)
    └─ Find relations between atoms (if requested)
    │
    ▼
OUTPUT
    │
    ├─ Print symmetrized tensor
    ├─ Print in LaTeX format (if requested)
    ├─ Print equivalent configurations
    └─ Print debug information (if requested)
```

## Key Components

### 1. Input Layer
- **input.py**: Command-line parsing, input validation, MAGNDATA integration
- **magndata.py**: Interface to MAGNDATA database of magnetic structures

### 2. External Symmetry Engine
- **findsym** (C program): Determines space group symmetry
- **fslib.py**: Python interface to findsym

### 3. Symmetry Processing
- **symT.py**: Symmetry operations, basis transformations
- **symmetry.py**: Symmetry class, coordinate transformations
- **groups.py**: Group theory utilities

### 4. Tensor Operations
- **tensors.py**: Symbolic tensor class, transformations
- **symmetrize.py**: Core symmetrization algorithms

### 5. Specialized Features
- **noso.py/noso_new.py**: Symmetry without spin-orbit coupling
- **find_eq.py**: Equivalent magnetic configurations
- **mham.py**: Magnetic Hamiltonian calculations
- **hsnf/**: Hermite Smith Normal Form for lattice operations
- **rename.py**: Tensor component renaming

### 6. Orchestration
- **funcs_main.py**: Main workflow for both modes
- **__main__.py**: Command-line entry point

## Two Operation Modes

### Mode: res (Response Functions)
Calculates symmetry-allowed form of response tensors (e.g., conductivity, magnetoresistance)

**Flow:**
1. Parse input (operators op1, op2)
2. Get symmetry operations
3. Create tensor with appropriate rank
4. Define transformation rules for operators
5. Apply symmetry constraints
6. Apply Onsager relations (if applicable)
7. Symmetrize indices (if specified)
8. Output result

**Features:**
- Projections on specific atoms
- Relations between different atoms
- Equivalent magnetic configurations
- Expansion in magnetic moments
- Symmetry without spin-orbit coupling

### Mode: mham (Magnetic Hamiltonian)
Calculates symmetry-allowed form of magnetic Hamiltonians

**Flow:**
1. Parse input (atomic sites)
2. Get nonmagnetic symmetry operations
3. Create Hamiltonian tensor
4. Apply symmetry constraints
5. Find equivalent sites (if requested)
6. Output result

**Features:**
- Multi-site Hamiltonians
- Site permutations
- Equivalent site combinations

## Dependencies

### Python Packages
- numpy, scipy: Numerical computations
- sympy: Symbolic mathematics
- pandas, lxml, beautifulsoup4: MAGNDATA parsing
- pymatgen: Crystal structure handling
- prettytable: Output formatting
- future, six: Python 2/3 compatibility

### External Programs
- findsym (C program): Space group symmetry determination

### External Data
- MAGNDATA: Database of magnetic structures

## File Structure

```
symmetr/
├── __init__.py          # Package initialization
├── __main__.py          # Command-line entry point
├── input.py             # Input parsing
├── funcs_main.py        # Main orchestration
├── symT.py              # Symmetry operations
├── fslib.py             # Findsym interface
├── tensors.py           # Tensor class
├── symmetrize.py        # Symmetrization algorithms
├── symmetry.py          # Symmetry class
├── mham.py              # Magnetic Hamiltonians
├── noso.py              # No spin-orbit (old)
├── noso_new.py          # No spin-orbit (new)
├── find_eq.py           # Equivalent configurations
├── groups.py            # Group theory
├── magndata.py          # MAGNDATA interface
├── rename.py            # Tensor renaming
├── conv_index.py        # Index conversions
├── version.py           # Version info
├── findsym/             # External findsym program
│   ├── findsym          # C executable
│   └── *.txt            # Data files
└── hsnf/                # Hermite Smith Normal Form
    ├── Z_module.py
    ├── integer_system.py
    └── utils.py
```

## Key Design Patterns

1. **Strategy Pattern**: Different transformation rules for different operators
2. **Builder Pattern**: Tensor construction with incremental configuration
3. **Facade Pattern**: Simple interface to complex findsym operations
4. **Template Method**: Common symmetrization workflow with mode-specific steps
