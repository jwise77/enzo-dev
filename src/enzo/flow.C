#include "EnzoFormat.h"
#include <stdio.h>

#include "flowdefs.h"

void flow_trace1(const char *name) {
  void print_flow_trace(const char *io, const char *name);

  flow_trace_level = flow_trace_level + 1;
  print_flow_trace("> ", name);
}

void flow_trace2(const char *name) {
  void print_flow_trace(const char *io, const char *name);

  print_flow_trace("< ", name);
  flow_trace_level = flow_trace_level - 1;
}

void print_flow_trace(const char *io, const char *name) {
  enzo::print(flow_trace_fptr, "{:8d} {}\n", flow_trace_level, name);
}
