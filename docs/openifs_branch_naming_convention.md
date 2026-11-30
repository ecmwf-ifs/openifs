# OpenIFS Branching and Tagging Convention

## Branch Naming

```text
openifs-<support-period>/CY<cycle-number>.<dot-release>
```

**Example:** `openifs-lts/CY48R1.1`

### `<support-period>`

`<support-period>` indicates the maintenance status or expected support duration of the branch. It does not indicate a level of user support. User support for all OpenIFS releases is provided on a best-endeavours basis.

- **lts** - Long-term support, defined by the IFS cycle support time. These cycles often relate to cycles used for ERA or, for example, the cycle that forms part of EC-Earth4 (e.g., 48R1.1).
- **mts** - Medium-term support (normally 2 years after release).
- **deprecated** - Branch no longer supported because, for example, it is out of the support period or the code has been superseded.
- **unsupported** - Not all IFS cycles will be formally released as OpenIFS. The code and ifs-test will be made available, but initial conditions from the datahub for that cycle are not guaranteed.

### `<cycle-number>`

The IFS cycle number (e.g., 48R1, 49R1). These cycle numbers generally relate to operational cycles, with the exception being cycles for ERA.

### `<dot-release>`

A number to identify a scientifically stable, bit-comparable release (e.g., 48R1.0, 48R1.1). A change to the dot-release number signifies a change in scientific answers. It is important to note :

- the dot-release number should relate to an IFS dot-release.
- Not all releases, particularly **unsupported** releases, will have a dot release number.

## Tag Naming

```text
openifs-<cycle-number>.<dot-release>_<date-of-tag>
```

where `<date-of-tag>` is the tag date in YYYYMMDD format.

**Example:** `openifs-48r1.1_20260825`

### `<cycle-number>` and `<dot-release>`

As defined for the branch naming, except that the cycle name is lower-case to match previous openifs naming convention.

### `<date-of-tag>` in form YYYYMMDD

Represents a change to OpenIFS that is scientifically bit-comparable, e.g., bit-comparable bug fixes or changes to the scripts. If a change leads to a change in scientific output, then the dot-release number will increase.

## Note

This naming convention is a guide and is liable to change.