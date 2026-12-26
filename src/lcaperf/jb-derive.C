//----------------------------------------------------------------------
//
// Usage: jb-derive <operation> <new-metric> <argument1> [<argument2> ...]
//
// Description: Derive a new metric in terms of existing counters or
// Description: other previously-derived metrics
//
// Arguments:
//
//    Arguments depend on the operation; below we list the available operations
//    and their arguments.  We use the following notation for argument names:
//
//    "x" is the new derived counter
//    "y" and "z" are existing counters
//    "z[]" is an attribute, indexed by i
//    "a" is a (real) scalar
//    "i" in the descriptions refers to the index of the independent metric
//
//
// LOCAL UNARY OPERATORS
// ---------------------
//
// Arguments:
//
//    Counter x
//    Real    a
//    Counter y
//
// Operators:
//
//    scale      x(i) <-- a * y(i)
//    offset     x(i) <-- a + y(i)
//    invscale   x(i) <-- a / y(i)
//
//
// LOCAL BINARY OPERATORS
// ----------------------
//
// Arguments:
//
//    Counter x
//    Counter y
//    Counter z
//
// Operators:
//
//    [add | +]   x(i) <-- y(i) + z(i)
//    [sub | -]   x(i) <-- y(i) - z(i)
//    [div | /]   x(i) <-- y(i) / z(i)
//    [mul | *]   x(i) <-- y(i) * z(i)
//
//
// REDUCTION OPERATORS
// -------------------
//
// Arguments:
//
//    Counter x
//    Counter y
//    Attribute z
//
// Operators:
//
//    sum         x(i) <-- sum of y(i) over different z
//    min         x(i) <-- minimum of y(i) over different z
//    max         x(i) <-- maximum of y(i) over different z
//    avg         x(i) <-- average of y(i) over different z
//
//
// FINITE DIFFERENCE OPERATORS
// ---------------------------
//
// (For I and D operators, x(i) are sorted such that x(i-1) < x(i))
//
// Arguments:
//
//    Counter x
//    Counter y
//    Attribute z
//
// Operators:
//
//    I           x(n) <-- y(0) + (z(1)-z(0))*y(1) + ... + (z(n)-z(n-1))*y(n)
//
//    D (i = 0)   x(i) <-- y(0)
//    D (i > 0)   x(i) <-- (y(i) - y(i-1)) / (z(i) - z(i-1))
//
//
// INTERPOLATION OPERATOR
// ----------------------
//
// Arguments:
//
//    Counter x
//    Counter y
//    Attribute z
//
// Operators:
//
//    interpolate (z(i) != "*") x(i) <-- z(i)
//    interpolate (z(i) != "*") x(i) <-- z(i1) + (z(i2)-z(i1)) / (y(i2)-y(i1))
//             where i1 s.t. y(i1) < y(i) and z(k) < z(i1) ==> @@@@@
//             and   i2 = minarg_k y(k) > y(i)
//
//----------------------------------------------------------------------
//
// Copyright 2004 James Bordner
// Copyright 2004 Laboratory for Computational Astrophysics
// Copyright 2004 Regents of the University of California
//
//----------------------------------------------------------------------

#include "jb.h"
#include "sort.h"

// Purpose: Streaming/batch CLI post-processor (`stdin` -> `stdout`) that derives a new
//   `"derived"` counter (`new_metric`) from existing counters or attributes in an lcaperf
//   performance stream.
//
// Governing Operations & Sentinel Conventions:
//   Missing entries are represented as `"*"` in text records and `STAR_FLOAT` (-999999)
//   during grouped arithmetic, propagating missing status through outputs. Local unary
//   (`scale`, `offset`, `invscale`) and binary (`add`/`+`, `sub`/`-`, `mul`/`*`, `div`/`/`)
//   operators evaluate per record. Grouped operators aggregate or differentiate over
//   records sharing the same rotated region root (`jb_augregion_root_`): `sum`/`min`/
//   `max`/`avg` reductions, forward quadrature `I` (`value += (x - xprev) * y`), backward
//   difference `D` (`(y - yprev) / (x - xprev)` with `z(0) = y(0)`), and piecewise linear
//   `interpolate` filling `"*"` entries across sorted attribute values `x`.
//
// Algorithm Steps:
//   Step 1: Parse `<operation>`, `<new_metric>`, and operands from `argv`, then copy globals.
//   Step 2: Read the header, append `<new_metric>` with type `"derived"`, and print it.
//   Step 3: If unary or binary, stream records and compute the derived column on the fly.
//   Step 4: Otherwise load all records, rotate the target attribute to the trailing key
//           slot (`jb_augregion_rotate_`), and sort by rotated region key or numeric `x`.
//   Step 5: Partition into contiguous `jb_augregion_root_` groups, apply reduction,
//           quadrature/difference, or linear interpolation, and emit updated `Records`.
//
// Residency & Memory Invariants:
//   Serial single-process CLI tool; local operators run in O(1) record memory, while
//   grouped operators load the full record table and heap-allocate `reg_struct` entries.
int main(int argc, char **argv) {
  string operation;
  string new_metric;
  vector<string> arguments;
  map<string, string> Globals;
  vector<string> Attribute_names;
  vector<string> Counter_names;
  vector<string> Counter_types;
  string augregion;
  vector<string> counters;
  vector<string> augregion_split;
  map<string, vecstr> Records;

  vector<struct reg_struct *> aug_regions;

  char svalue[20];

  // Log start

  jb_log("start", argv[0]);

  // Step 1: Parse command-line arguments and copy globals

  if (argc < 3) {
    fprintf(stderr, "Usage: %s <operation> <new_metric> [args...]\n", argv[0]);
    return 1;
  }
  operation = argv[1];
  new_metric = argv[2];
  for (int i = 3; i < argc; i++) {
    arguments.push_back(argv[i]);
  }

  FILE *fp = stdin;

  // -----------------------------------------------------------------------
  // Read and write globals
  // -----------------------------------------------------------------------

  jb_read_globals(fp, Globals);
  jb_print_globals(Globals);

  // -----------------------------------------------------------------------
  // Step 2: Read, modify, and write data header
  // -----------------------------------------------------------------------

  jb_read_header(fp, Attribute_names, Counter_names, Counter_types);

  Counter_names.push_back(new_metric);
  Counter_types.push_back("derived");

  jb_print_header(Attribute_names, Counter_names, Counter_types);

  // -----------------------------------------------------------------------
  // Step 3a: Local unary operators (streaming per-record evaluation)
  // -----------------------------------------------------------------------

  if (operation == "scale" || operation == "offset" || operation == "invscale") {
    // Get arguments

    double a;
    size_t iy;

    a = atof(arguments[0].c_str());
    for (iy = 0; iy < Counter_names.size() && arguments[1] != Counter_names[iy]; iy++)
      ;

    // Check arguments

    if (iy >= Counter_names.size()) {
      fprintf(stderr, "%s Error: no Counter named %s!\n", argv[0], arguments[1].c_str());
    }

    // Perform operation

    while (jb_read_next_record(fp, Attribute_names.size(), Counter_names.size() - 1, augregion,
                               counters)) {
      char value[20];
      if (counters[iy] == "*") {
        std::snprintf(value, sizeof(value), "*");
      } else {
        double y = atof(counters[iy].c_str());
        if (operation == "scale")
          std::snprintf(value, sizeof(value), "%g", a * y);
        if (operation == "offset")
          std::snprintf(value, sizeof(value), "%g", a + y);
        if (operation == "invscale")
          std::snprintf(value, sizeof(value), "%g", a / y);
      }

      counters.push_back(value);

      jb_print_record(augregion, counters);
    }
  }

  // -----------------------------------------------------------------------
  // Step 3b: Local binary operators (streaming per-record evaluation)
  // -----------------------------------------------------------------------

  if (operation == "add" || operation == "sub" || operation == "div" || operation == "mul" ||
      operation == "+" || operation == "-" || operation == "/" || operation == "*") {
    // Get arguments

    size_t ix, iy;

    for (iy = 0; iy < Counter_names.size() && arguments[0] != Counter_names[iy]; iy++)
      ;
    for (ix = 0; ix < Counter_names.size() && arguments[1] != Counter_names[ix]; ix++)
      ;

    // Check arguments

    if (iy >= Counter_names.size()) {
      fprintf(stderr, "%s Error: no Counter named %s!\n", argv[0], arguments[0].c_str());
    }
    if (ix >= Counter_names.size()) {
      fprintf(stderr, "%s Error: no Counter named %s!\n", argv[0], arguments[1].c_str());
    }

    // Perform operation

    while (jb_read_next_record(fp, Attribute_names.size(), Counter_names.size() - 1, augregion,
                               counters)) {
      if (counters[ix] == "*" || counters[iy] == "*") {
        std::snprintf(svalue, sizeof(svalue), "*");
      } else {
        double x = atof(counters[ix].c_str());
        double y = atof(counters[iy].c_str());
        if (operation == "add" || operation == "+")
          std::snprintf(svalue, sizeof(svalue), "%g", y + x);
        if (operation == "sub" || operation == "-")
          std::snprintf(svalue, sizeof(svalue), "%g", y - x);
        if (operation == "mul" || operation == "*")
          std::snprintf(svalue, sizeof(svalue), "%g", y * x);
        if (operation == "div" || operation == "/")
          std::snprintf(svalue, sizeof(svalue), "%g", y / x);
      }

      counters.push_back(svalue);

      jb_print_record(augregion, counters);
    }
  }

  // =======================================================================
  // Step 4: Load, rotate, and sort records for grouped/ordered operators
  // =======================================================================

  if (operation == "sum" || operation == "min" || operation == "max" || operation == "avg" ||
      operation == "I" || operation == "D" || operation == "interpolate") {
    size_t ix, iy;

    for (iy = 0; iy < Counter_names.size() && arguments[0] != Counter_names[iy]; iy++)
      ;
    for (ix = 0; ix < Attribute_names.size() && arguments[1] != Attribute_names[ix]; ix++)
      ;

    // Check arguments

    if (iy >= Counter_names.size()) {
      fprintf(stderr, "%s Error: no Counter named %s!\n", argv[0], arguments[0].c_str());
    }
    if (ix >= Attribute_names.size()) {
      fprintf(stderr, "%s Error: no Attribute named %s!\n", argv[0], arguments[1].c_str());
    }

    // Adjust attribute index

    ++ix;

    // Generate list aug_regions of
    // [sorted-aug-regions, original aug-regions, indices, values-to-reduce]

    jb_read_records(fp, Attribute_names.size(), Counter_names.size() - 1, Records);

    map<string, vecstr>::iterator it_augregion;
    for (it_augregion = Records.begin(); it_augregion != Records.end(); ++it_augregion) {
      double x, y;

      string augregion = it_augregion->first;

      if (Records[augregion][iy] == "*") {
        y = STAR_FLOAT;
      } else {
        y = atof(Records[augregion][iy].c_str());
      }

      string augregion_r;
      jb_augregion_rotate_(augregion, ix, augregion_r);

      jb_split(augregion, augregion_split);

      if (augregion_split[ix] == "*") {
        x = STAR_FLOAT;
      } else {
        x = atof(augregion_split[ix].c_str());
      }

      struct reg_struct *pregyx = new reg_struct;
      pregyx->sorted = augregion_r;
      pregyx->original = augregion;
      pregyx->y = y;
      pregyx->x = x;

      aug_regions.push_back(pregyx);
    }

    // Sort depending on operation type

    if (operation == "sum" || operation == "min" || operation == "max" || operation == "avg") {
      jb_sort_sorted(aug_regions, 0, aug_regions.size() - 1);
    } else if (operation == "D" || operation == "I" || operation == "interpolate") {
      jb_sort_x(aug_regions, 0, aug_regions.size() - 1);
    }

    int istart, iend;
    string root_start, root_end;
    double value;
    istart = 0;

    // Get aug_region's root

    // Step 5: Partition by `jb_augregion_root_` and evaluate grouped operators

    bool isFinished = false;

    while (!isFinished) {
      // Find ending index for reduction

      iend = istart;
      root_start = jb_augregion_root_(aug_regions[istart]->sorted);
      root_end = root_start;
      while (!isFinished && root_start == root_end) {
        ++iend;
        if (static_cast<size_t>(iend) >= aug_regions.size()) {
          isFinished = true;
        } else {
          root_end = jb_augregion_root_(aug_regions[iend]->sorted);
        }
      }

      // ----------------------------------------------------------------------
      // Reduction operations
      // ----------------------------------------------------------------------

      if (operation == "sum" || operation == "min" || operation == "max" || operation == "avg") {
        value = aug_regions[istart]->y;

        double y;

        for (int i = istart + 1; i < iend; i++) {
          y = aug_regions[i]->y;
          if (value == STAR_FLOAT or y == STAR_FLOAT) {
            value = STAR_FLOAT;
          } else if (operation == "sum") {
            value = value + y;
          } else if (operation == "min" and value > y) {
            value = y;
          } else if (operation == "max" and value < y) {
            value = y;
          } else if (operation == "avg") {
            value = value + y;
          }
        }

        if (operation == "avg" and value != STAR_FLOAT) {
          value = value / (iend - istart);
        }

        // Store the values

        std::snprintf(svalue, sizeof(svalue), "%g", value);
        for (int i = istart; i < iend; i++) {
          augregion = aug_regions[i]->original;
          Records[augregion].push_back(svalue);
        }
      }

      // ----------------------------------------------------------------------
      // Difference/quadrature operations
      // ----------------------------------------------------------------------

      if (operation == "D" || operation == "I") {
        double x, y, xprev, yprev;

        y = aug_regions[istart]->y;
        x = aug_regions[istart]->x;
        yprev = y;
        xprev = x;
        value = y;

        // First value z(0) is y(0)

        augregion = aug_regions[istart]->original;
        std::snprintf(svalue, sizeof(svalue), "%g", value);
        Records[augregion].push_back(svalue);
        for (int i = istart + 1; i < iend; i++) {
          y = aug_regions[i]->y;
          x = aug_regions[i]->x;
          // compute value
          if (value == STAR_FLOAT || y == STAR_FLOAT || x == STAR_FLOAT) {
            value = STAR_FLOAT;
          } else {
            double xv = x;
            double xvprev = xprev;
            if (operation == "I") {
              value = value + (xv - xvprev) * y;
            } else if (operation == "D") {
              value = (y - yprev) / (xv - xvprev);
            }
          }

          // store value
          augregion = aug_regions[i]->original;
          std::snprintf(svalue, sizeof(svalue), "%g", value);
          Records[augregion].push_back(svalue);
          yprev = y;
          xprev = x;
        }
      }

      // ----------------------------------------------------------------------
      // Interpolation operation
      // ----------------------------------------------------------------------

      if (operation == "interpolate") {
        double x, y, x_first, y_first, x_second, y_second;
        int i_first, i_second, i_last;

        x = aug_regions[istart]->x;
        y = aug_regions[istart]->y;

        // Find i_first
        i_first = istart;
        while (i_first < iend) {
          if (aug_regions[i_first]->y != STAR_FLOAT)
            break;
          ++i_first;
        }

        // Find i_last
        i_last = iend - 1;
        while (i_last >= i_first) {
          if (aug_regions[i_last]->y != STAR_FLOAT)
            break;
          --i_last;
        }

        // If at most one y is not "*"...

        if (i_first == iend || i_first == i_last) {
          // nothing to interpolate
          if (i_first == iend)
            value = STAR_FLOAT;
          // one value to "interpolate"--assume constant
          else if (i_first == i_last)
            value = aug_regions[i_first]->y;
          for (int i = istart; i < iend; i++) {
            augregion = aug_regions[i]->original;
            std::snprintf(svalue, sizeof(svalue), "%g", value);
            Records[augregion].push_back(svalue);
          }
        } else {
          // If at least two y's are not "*"...

          x_first = aug_regions[i_first]->x;
          y_first = aug_regions[i_first]->y;

          // Find i_second
          i_second = i_first + 1;
          while (i_second < iend) {
            if (aug_regions[i_second]->y != STAR_FLOAT)
              break;
            ++i_second;
          }

          x_second = aug_regions[i_second]->x;
          y_second = aug_regions[i_second]->y;

          for (int i = istart; i < iend; i++) {
            x = aug_regions[i]->x;
            y = aug_regions[i]->y;
            if (i < i_second && y == STAR_FLOAT) {
              value = y_first + (x - x_first) / (x_second - x_first) * (y_second - y_first);
            } else if (i < i_second && y != STAR_FLOAT) {
              value = y;
            } else {
              // assert (i == i_second), so we know y != "*"
              value = aug_regions[i]->y;
              // also move to next (i_first, i_second) if needed
              if (i_second != i_last) {
                i_first = i_second;
                x_first = aug_regions[i_first]->x;
                y_first = aug_regions[i_first]->y;

                // Find i_second
                i_second = i_first + 1;
                while (i_second < iend) {
                  if (aug_regions[i_second]->y != STAR_FLOAT)
                    break;
                  ++i_second;
                }
                x_second = aug_regions[i_second]->x;
                y_second = aug_regions[i_second]->y;
              }
            }
            augregion = aug_regions[i]->original;
            std::snprintf(svalue, sizeof(svalue), "%g", value);
            Records[augregion].push_back(svalue);
          }
        }
      }
      // Prepare for next reduction

      istart = iend;
    }
    jb_print_records(Records);
  }
  jb_log("stop", argv[0]);
}
