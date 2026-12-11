#ifndef EAL_INT_H
#define EAL_INT_H

class ealInt {
 public:
  ealInt(Eint size = 1);

  ~ealInt();

  ealInt(const ealInt &);

  void Zero();
  Eint Sum();
  Eint Min();
  Eint Max();
  void ReduceSum();
  void ReduceMin();
  void ReduceMax();
  Eint GlobalSum();
  Eint GlobalMin();
  Eint GlobalMax();

  void Bcast(Eint FromProcessor);
  void Print(const char *fmt = NULL, FILE *stream = NULL);
  void PrintWithIndex(const char *fmt = NULL, FILE *stream = NULL);
  Eint *Array;

  Eint &operator[](Eint);
  Eint operator[](Eint) const;

  /******** Assignment ********/
  const ealInt &operator=(const ealInt &);
  const ealInt &operator=(const Eint &);

  const ealInt &operator+=(const ealInt &);
  const ealInt &operator+=(const Eint &);

  const ealInt &operator-=(const ealInt &);
  const ealInt &operator-=(const Eint &);

  const ealInt &operator*=(const ealInt &);
  const ealInt &operator*=(const Eint &);

  const ealInt &operator/=(const ealInt &);
  const ealInt &operator/=(const Eint &);

  /******** Mathematical ********/
  const ealInt operator+(const ealInt &);
  const ealInt operator+(const Eint &);

  const ealInt operator-(const ealInt &);
  const ealInt operator-(const Eint &);

  const ealInt operator*(const ealInt &);
  const ealInt operator*(const Eint &);

  const ealInt operator/(const ealInt &);
  const ealInt operator/(const Eint &);

  inline Eint ReturnSize() { return Size; };

 private:
  Eint Size;
};

#endif
