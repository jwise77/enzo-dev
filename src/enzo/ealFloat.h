#ifndef EAL_FLOAT_H
#define EAL_FLOAT_H

class ealFloat {
 public:
  ealFloat(Eint size = 1, Real start = 0., Real end = 1., const char *axis_type = "none");

  ~ealFloat();

  ealFloat(const ealFloat &);

  void Zero();
  void Log(Real start, Real end);
  void Linear(Real start, Real end);
  Real Sum();
  Real Min();
  Real Max();
  void ReduceSum();
  void ReduceMin();
  void ReduceMax();
  Real GlobalSum();
  Real GlobalMin();
  Real GlobalMax();

  void Bcast(Eint FromProcessor);
  void Print(const char *fmt = NULL, FILE *stream = NULL);
  void PrintWithIndex(const char *fmt = NULL, FILE *stream = NULL);
  Real *Array;

  Real &operator[](Eint);
  Real operator[](Eint) const;

  /******** Assignment ********/
  const ealFloat &operator=(const ealFloat &);
  const ealFloat &operator=(const Real &);

  const ealFloat &operator+=(const ealFloat &);
  const ealFloat &operator+=(const Real &);

  const ealFloat &operator-=(const ealFloat &);
  const ealFloat &operator-=(const Real &);

  const ealFloat &operator*=(const ealFloat &);
  const ealFloat &operator*=(const Real &);

  const ealFloat &operator/=(const ealFloat &);
  const ealFloat &operator/=(const Real &);

  /******** Mathematical ********/
  const ealFloat operator+(const ealFloat &);
  const ealFloat operator+(const Real &);

  const ealFloat operator-(const ealFloat &);
  const ealFloat operator-(const Real &);

  const ealFloat operator*(const ealFloat &);
  const ealFloat operator*(const Real &);

  const ealFloat operator/(const ealFloat &);
  const ealFloat operator/(const Real &);

  inline Eint ReturnSize() { return Size; };

 private:
  Eint Size;
};

#endif /* ENZO_ANALYSIS_FLOAT_ARRAY_H */
