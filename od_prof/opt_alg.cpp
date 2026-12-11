#include"opt_alg.h"

solution MC(matrix(*ff)(matrix, matrix, matrix), int N, matrix lb, matrix ub, double epsilon, int Nmax, matrix ud1, matrix ud2)
{
	// Zmienne wej�ciowe:
	// ff - wska�nik do funkcji celu
	// N - liczba zmiennych funkcji celu
	// lb, ub - dolne i g�rne ograniczenie
	// epslion - zak��dana dok�adno�� rozwi�zania
	// Nmax - maksymalna liczba wywo�a� funkcji celu
	// ud1, ud2 - user data
	try
	{
		solution Xopt;
		Xopt = rand_mat(N);									// losujemy macierz Nx1 stosuj�c rozk�ad jednostajny na przedziale [0,1]
		for (int i = 0; i < N; ++i)							// przeskalowywujemy rozwi�zanie do przedzia�u [lb, ub]
			Xopt.x(i) = (ub(i) - lb(i)) * Xopt.x(i) + lb(i);
		Xopt.fit_fun(ff, ud1, ud2);							// obliczamy warto�� funkcji celu
		Xopt.ud = (Xopt.y);									// warto�� funckji celu zapami�tujemy w macierzy ud
		if (Xopt.y < epsilon)								// sprawdzamy 1. kryterium stopu
		{
			Xopt.flag = 1;
			return Xopt;
		}
		solution X;
		while (true)
		{
			X = rand_mat(N);									// losujemy macierz Nx1 stosuj�c rozk�ad jednostajny na przedziale [0,1]
			for (int i = 0; i < N; ++i)							// przeskalowywujemy rozwi�zanie do przedzia�u [lb, ub]
				X.x(i) = (ub(i) - lb(i)) * X.x(i) + lb(i);
			X.fit_fun(ff, ud1, ud2);							// obliczmy warto�� funkcji celu
			if (X.y < Xopt.y)
			{
				Xopt = X;
				if (Xopt.y < epsilon)							// sprawdzmy 1. kryterium stopu
				{
					Xopt.flag = 1;								// flaga = 1 ozancza znalezienie rozwi�zanie z zadan� dok�adno�ci�
					break;
				}
			}
			if (solution::f_calls > Nmax)						// sprawdzmy 2. kryterium stopu
			{
				Xopt.flag = 0;									// flaga = 0 ozancza przekroczenie maksymalnej liczby wywo�a� funkcji celu
				break;
			}
			Xopt.ud.add_row(Xopt.y);							// warto�� funckji dodajemy jako kolejny wiersz macierzy ud
		}
		Xopt.ud.add_row(Xopt.y);
		return Xopt;
	}
	catch (string ex_info)
	{
		throw ("solution MC(...):\n" + ex_info);
	}
}

double* expansion(matrix(*ff)(matrix, matrix, matrix), double x0, double d, double alpha, int Nmax, matrix ud1, matrix ud2)
{
	try
	{
		double* p = new double[2] { 0, 0 };
		//Tu wpisz kod funkcji
		solution::clear_calls();
        solution X0(x0);
        solution X1(x0 + d);
        X0.fit_fun(ff, ud1, ud2);
        X1.fit_fun(ff, ud1, ud2);
        vector<solution> x_v;

        x_v.push_back(X0);
        x_v.push_back(X1);

        if (X0.y == X1.y) {
            p[0] = X0.x(0);
            p[1] = X1.x(0);
            return p;
        }
        if (X0.y < X1.y) {
            d = -d;
            X1.x(0) = X0.x(0) + d;
            X1.fit_fun(ff, ud1, ud2);
            x_v[1] = X1;
            if (X1.y(0) >= X0.y(0)) {
                p[0] = X1.x(0);
                p[1] = X0.x(0) - d;
                return p;
            }
        }

        int i = 0;
        do
        {
            i++;
            if (solution::f_calls > Nmax) {
                throw string("> Nmax");
            }
            x_v.push_back(x0 + pow(alpha, i) * d);
            x_v[i + 1].fit_fun(ff, ud1, ud2);
        } while (x_v[i].y(0) > x_v[i + 1].y(0));

        if (d > 0) {
            p[0] = x_v[i - 1].x(0);
            p[1] = x_v[i + 1].x(0);
        }
        else {
            p[0] = x_v[i + 1].x(0);
            p[1] = x_v[i - 1].x(0);
        }

		return p;
	}
	catch (string ex_info)
	{
		throw ("double* expansion(...):\n" + ex_info);
	}
}

solution fib(matrix(*ff)(matrix, matrix, matrix), double a, double b, double epsilon, matrix ud1, matrix ud2)
{
	try
	{
		solution Xopt;
		//Tu wpisz kod funkcji
		solution::clear_calls();

		double c;
		double d;
		vector<double> theta = { 1, 1 };
		int k = 1;

		while (theta[k] <= (b - a) / epsilon)
        {
            theta.push_back(theta[k] + theta[k - 1]);
            ++k;
        }

        c = b - theta[k - 1] / theta[k] * (b - a);
        d = a + b - c;
        Xopt.ud = matrix(b - a); /// tu

        for (int i = 0; i < k - 2; i++) {
          matrix f(2, 1);
          f(0) = c;
          f(1) = d;
          Xopt.x = f;
          Xopt.fit_fun(ff, ud1, ud2);
          if (Xopt.y(0) < Xopt.y(1)) {
            b = d;
          } else {
            a = c;
          }

          c = b - theta[k - i - 2] / theta[k - i - 1] * (b - a);
          d = a + b - c;
          Xopt.ud.add_row(b - a); /// tu
        }

        Xopt.x = c;
        Xopt.fit_fun(ff, ud1, ud2);
        return Xopt;
        } catch (string ex_info) {
          throw("solution fib(...):\n" + ex_info);
        }
}

solution lag(matrix(*ff)(matrix, matrix, matrix), double a, double b, double epsilon, double gamma, int Nmax, matrix ud1, matrix ud2)
{
		try
	{
		solution Xopt;
		//Tu wpisz kod funkcji
		solution::clear_calls();

                int i = 0;
                double c = (a + b) / 2.0;
                double d = c;
                double d_prev = c;

                solution A(a), B(b), C(c), D;
                A.y = A.fit_fun(ff, ud1, ud2);
                B.y = B.fit_fun(ff, ud1, ud2);
                C.y = C.fit_fun(ff, ud1, ud2);

                double fa = m2d(A.y);
                double fb = m2d(B.y);
                double fc = m2d(C.y);
                double fd = fc;
                Xopt.ud = matrix(b - a); /// tu

                while (true) {
                  double l = fa * (b * b - c * c) + fb * (c * c - a * a) +
                             fc * (a * a - b * b);

                  double m = fa * (b - c) + fb * (c - a) + fc * (a - b);

                  if (m <= 0)
                    throw string("m <= 0 (parabola nie ma minimum)");

                  d_prev = d;
                  d = 0.5 * l / m;

                  if (a < d && d < c) {
                    D = solution(d);
                    D.y = D.fit_fun(ff, ud1, ud2);
                    fd = m2d(D.y);

                    if (fd < fc) {
                      b = c;
                      fb = fc;
                      c = d;
                      fc = fd;
                    } else {
                      a = d;
                      fa = fd;
                    }
                  } else if (c < d && d < b) {
                    D = solution(d);
                    D.y = D.fit_fun(ff, ud1, ud2);
                    fd = m2d(D.y);

                    if (fd < fc) {
                      a = c;
                      fa = fc;
                      c = d;
                      fc = fd;
                    } else {
                      b = d;
                      fb = fd;
                    }
                  } else
                    throw string("d poza przedzialem (a, b)");

                  i++;
                  Xopt.ud.add_row(b - a); /// tu
                  if (solution::f_calls > Nmax)
                    throw string(
                        "Przekroczono maksymalna liczbe wywolan funkcji celu");

                  if (b - a < epsilon || fabs(d - d_prev) < gamma)
                    break;
                }
                Xopt.x = D.x;
                Xopt.y = D.y;
                Xopt.flag = 0; /// tu
                return Xopt;
                } catch (string ex_info) {
                  throw("solution lag(...):\n" + ex_info);
                }
}

solution HJ(matrix(*ff)(matrix, matrix, matrix), matrix x0, double s, double alpha, double epsilon, int Nmax, matrix ud1, matrix ud2)
{
	try
	{
		solution Xopt;
		//Tu wpisz kod funkcji
                solution::clear_calls();
                solution X;
                solution X_b(x0);
                solution X_b_old;
                matrix traj;   //trajektoria rozwiazan bazowych, wiersz = punkt

                X_b.fit_fun(ff, ud1, ud2);
                traj = trans(X_b.x); //punkt startowy jako pierwszy wiersz

                do {
                  X = HJ_trial(ff, X_b, s, ud1, ud2);

                  if (m2d(X_b.y) > m2d(X.y)) {

                    do {
                      X_b_old = X_b;
                      X_b = X;
                      traj.add_row(trans(X_b.x));    //dopisanie nowej bazy do trajektorii
                      X.x = 2.0 * X_b.x - X_b_old.x;
                      X.fit_fun(ff, ud1, ud2);
                      X = HJ_trial(ff, X, s, ud1, ud2);

                      if (solution::f_calls > Nmax) {
                        throw("error");
                      }
                    } while (m2d(X.y) < m2d(X_b.y));
                    X = X_b;
                  } else {
                    s = alpha * s;
                  }

                  if (solution::f_calls > Nmax) {
                    throw string("error");  //string
                  }
                } while (s >= epsilon);

                Xopt = X_b;
                Xopt.ud = traj;				//trajektoria w ud

                return Xopt;
        } catch (string ex_info) {
          throw("solution HJ(...):\n" + ex_info);
        }
}

solution HJ_trial(matrix(*ff)(matrix, matrix, matrix), solution XB, double s, matrix ud1, matrix ud2)
{
	try
	{
          solution X;
          double N = get_len(XB.x);
          // Tu wpisz kod funkcji
          for (int j = 0; j < N; j++) {
            matrix e(N, 1, 0.0);
            e(j) = 1.0;

            X.x = XB.x + s * e;
            X.fit_fun(ff, ud1, ud2);
            XB.fit_fun(ff, ud1, ud2);

            if (m2d(X.y) < m2d(XB.y)) {
              XB = X;
            } else {
              X.x = XB.x - s * e;
              X.fit_fun(ff, ud1, ud2);
              if (m2d(X.y) < m2d(XB.y)) {
                XB = X;
              }
            }
          }

          return XB;
        } catch (string ex_info) {
          throw("solution HJ_trial(...):\n" + ex_info);
        }
}

solution Rosen(matrix(*ff)(matrix, matrix, matrix), matrix x0, matrix s0, double alpha, double beta, double epsilon, int Nmax, matrix ud1, matrix ud2)
{
	try
    {
        solution Xopt;
        solution::clear_calls();

        int n = get_len(x0);
        matrix traj;

        matrix D = ident_mat(n);          // kolumny = kierunki dj
        matrix lambda(n, 1, 0.0);         // lambda_j
        matrix p(n, 1, 0.0);              // p_j (liczba porazek)
        matrix s = s0;                    // biezace dlugosci krokow

        matrix xB = x0;
        solution XB(xB);
        XB.y = XB.fit_fun(ff, ud1, ud2);
        double fB = m2d(XB.y);
        traj = trans(xB);

        while (true)
        {
            for (int j = 0; j < n; ++j)
            {
                // punkt probny xt = xB + s_j * d_j
                matrix xt = xB;
                for (int k = 0; k < n; ++k)
                    xt(k) = xB(k) + s(j) * D(k, j);

                solution XT(xt);
                XT.fit_fun(ff, ud1, ud2);
                double ft = m2d(XT.y);

                if (ft < fB)
                {
                    xB = xt;
                    fB = ft;
                    lambda(j) += s(j);
                    s(j) *= alpha;
                }
                else
                {
                    s(j) *= -beta;
                    p(j) += 1;
                }
            }

            traj.add_row(trans(xB));

            // czy dla kazdego j: lambda_j != 0 i p_j != 0
            bool change = true;
            for (int j = 0; j < n; ++j)
                if (lambda(j) == 0 || p(j) == 0)
                {
                    change = false;
                    break;
                }

            if (change)
            {
                // zmiana bazy: Q_j = sum_{k>=j} lambda_k * d_k
                matrix Q(n, n, 0.0);
                for (int j = 0; j < n; ++j)
                    for (int r = 0; r < n; ++r)
                    {
                        double sum = 0.0;
                        for (int k = j; k < n; ++k)
                            sum += lambda(k) * D(r, k);
                        Q(r, j) = sum;
                    }

                // ortogonalizacja Grama-Schmidta
                matrix Dn(n, n, 0.0);
                for (int j = 0; j < n; ++j)
                {
                    matrix v = get_col(Q, j);
                    for (int k = 0; k < j; ++k)
                    {
                        double dot = 0.0;
                        for (int r = 0; r < n; ++r)
                            dot += Q(r, j) * Dn(r, k);
                        for (int r = 0; r < n; ++r)
                            v(r) -= dot * Dn(r, k);
                    }
                    double nv = norm(v);
                    for (int r = 0; r < n; ++r)
                        Dn(r, j) = v(r) / nv;
                }
                D = Dn;

                for (int j = 0; j < n; ++j)
                {
                    lambda(j) = 0.0;
                    p(j) = 0.0;
                    s(j) = s0(j);
                }
            }

            if (solution::f_calls > Nmax)
                throw string("Przekroczono maksymalna liczbe wywolan funkcji celu");

            // warunek stopu: max |s_j| < epsilon
            double smax = 0.0;
            for (int j = 0; j < n; ++j)
                if (fabs(s(j)) > smax)
                    smax = fabs(s(j));

            if (smax < epsilon)
                break;
        }

        Xopt.x = xB;
        Xopt.y = fB;
        Xopt.ud = traj;
        Xopt.flag = 1;

        return Xopt;
    }
	catch (string ex_info)
	{
		throw ("solution Rosen(...):\n" + ex_info);
	}
}

solution pen(matrix(*ff)(matrix, matrix, matrix), matrix x0, double c, double dc, double epsilon, int Nmax, matrix ud1, matrix ud2)
{
	try {
		solution Xopt;
		solution::clear_calls();

		// parametry metody sympleks Neldera-Meada uzywanej w kazdej iteracji
		const double s = 0.5, alpha = 1.0, beta = 0.5, gamma = 2.0, delta = 0.5;

		matrix x_prev = x0;
		int i = 0;
		while (true)
		{
			++i;
			// F(i)(x) = f(x) + c(i) * S(x); wspolczynnik c przekazywany do funkcji celu w ud2
			solution Xi = sym_NM(ff, x_prev, s, alpha, beta, gamma, delta, epsilon, Nmax, ud1, matrix(c));
			c = dc * c;

			if (solution::f_calls > Nmax)
				throw string("Przekroczono maksymalna liczbe wywolan funkcji celu");

			bool stop = norm(Xi.x - x_prev) < epsilon;
			x_prev = Xi.x;
			Xopt = Xi;
			if (stop)
				break;
		}
		Xopt.flag = 0;
		Xopt.ud = matrix(i);		// liczba iteracji metody funkcji kary
		return Xopt;
	}
	catch (string ex_info)
	{
		throw ("solution pen(...):\n" + ex_info);
	}
}

solution sym_NM(matrix(*ff)(matrix, matrix, matrix), matrix x0, double s, double alpha, double beta, double gamma, double delta, double epsilon, int Nmax, matrix ud1, matrix ud2)
{
	try
	{
		solution Xopt;
		int n = get_len(x0);

		// sympleks poczatkowy: p0 = x0, pi = p0 + s*ei
		solution* p = new solution[n + 1];
		p[0] = solution(x0);
		for (int i = 1; i <= n; ++i)
		{
			matrix e(n, 1, 0.0);
			e(i - 1) = 1.0;
			p[i] = solution(x0 + s * e);
		}
		for (int i = 0; i <= n; ++i)
			p[i].fit_fun(ff, ud1, ud2);

		int i_min = 0, i_max = 0;
		while (true)
		{
			// wierzcholek najlepszy i najgorszy (min != max)
			i_min = 0; i_max = 0;
			for (int i = 1; i <= n; ++i)
			{
				if (m2d(p[i].y) < m2d(p[i_min].y)) i_min = i;
				if (m2d(p[i].y) > m2d(p[i_max].y)) i_max = i;
			}
			if (i_min == i_max)
				i_max = (i_min == 0) ? 1 : 0;

			// srodek ciezkosci bez wierzcholka najgorszego
			matrix pc(n, 1, 0.0);
			for (int i = 0; i <= n; ++i)
				if (i != i_max)
					pc = pc + p[i].x;
			pc = (1.0 / n) * pc;

			// odbicie
			solution p_odb(pc + alpha * (pc - p[i_max].x));
			p_odb.fit_fun(ff, ud1, ud2);

			if (m2d(p_odb.y) < m2d(p[i_min].y))
			{
				// ekspansja
				solution p_e(pc + gamma * (p_odb.x - pc));
				p_e.fit_fun(ff, ud1, ud2);
				if (m2d(p_e.y) < m2d(p_odb.y))
					p[i_max] = p_e;
				else
					p[i_max] = p_odb;
			}
			else if (m2d(p[i_min].y) <= m2d(p_odb.y) && m2d(p_odb.y) < m2d(p[i_max].y))
			{
				p[i_max] = p_odb;
			}
			else
			{
				// zawezenie
				solution p_z(pc + beta * (p[i_max].x - pc));
				p_z.fit_fun(ff, ud1, ud2);
				if (m2d(p_z.y) >= m2d(p[i_max].y))
				{
					// redukcja wzgledem wierzcholka najlepszego
					for (int i = 0; i <= n; ++i)
						if (i != i_min)
						{
							p[i] = solution(p[i_min].x + delta * (p[i].x - p[i_min].x));
							p[i].fit_fun(ff, ud1, ud2);
						}
				}
				else
					p[i_max] = p_z;
			}

			if (solution::f_calls > Nmax)
			{
				delete[] p;
				throw string("Przekroczono maksymalna liczbe wywolan funkcji celu");
			}

			// warunek stopu: max ||p_min - p_i|| < epsilon
			i_min = 0;
			for (int i = 1; i <= n; ++i)
				if (m2d(p[i].y) < m2d(p[i_min].y)) i_min = i;
			double d_max = 0.0;
			for (int i = 0; i <= n; ++i)
				d_max = max(d_max, norm(p[i_min].x - p[i].x));
			if (d_max < epsilon)
				break;
		}

		Xopt = p[i_min];
		Xopt.flag = 0;
		delete[] p;
		return Xopt;
	}
	catch (string ex_info)
	{
		throw ("solution sym_NM(...):\n" + ex_info);
	}
}

static matrix (*ls_ff)(matrix, matrix, matrix) = nullptr;
matrix ls_x, ls_d, ls_ud1, ls_ud2;

static matrix ff_line(matrix h, matrix ud1, matrix ud2) {
  return ls_ff(ls_x + m2d(h) * ls_d, ls_ud1, ls_ud2);
}

bool over_limit(int Nmax) {
  if (solution::f_calls > Nmax || solution::g_calls > Nmax ||
      solution::H_calls > Nmax) {
    return true;
  }
  return true;
}

static double find_step(matrix (*ff)(matrix, matrix, matrix), matrix x,
                        matrix d, double epsilon, int Nmax, matrix ud1,
                        matrix ud2) {
  ls_ff = ff;
  ls_x = x;
  ls_ud1 = ud1;
  ls_ud2 = ud2;

  double a = 0.0, b = 1.0, prev = 0.0;
  solution A(a), B(b);

  A.fit_fun(ff_line);
  B.fit_fun(ff_line);

  if (m2d(A.y) > m2d(B.y)) {
    while (true) {
      solution N(2.0 * b);
      N.fit_fun(ff_line);
      if (m2d(N.y) >= m2d(B.y) || over_limit(Nmax)) {
        a = prev;
        b = 2.0 * b;
        break;
      }

      prev = b;
      b = 2.0 * b;
      B = N;
    }
  }

  solution H = golden(ff_line, a, b, epsilon, Nmax, ud1, ud2);
  return m2d(H.x);
}

solution SD(matrix(*ff)(matrix, matrix, matrix), matrix(*gf)(matrix, matrix, matrix), matrix x0, double h0, double epsilon, int Nmax, matrix ud1, matrix ud2)
{
	try
	{
		solution Xopt;
                solution X(x0);
                matrix x_prev;
                matrix d;
                matrix traj = trans(X.x);
                double flag = 0;

                while (true) {
                  d = -1.0 * X.g;
                  double h =
                      (h0 > 0) ? h0
                               : find_step(ff, X.x, d, epsilon, Nmax, ud1, ud2);

                  x_prev = X.x;
                  X.x = X.x + d * h;

                  traj.add_row(trans(X.x));
                  if (solution::f_calls > Nmax)
                    break;
                  if (norm(X.x - x_prev) < epsilon) {
                    flag = 1;
                    break;
                  }
                }

                X.fit_fun(ff, ud1, ud2);
                Xopt = X;
                Xopt.flag = flag;
                Xopt.ud = traj;

                return Xopt;
        } catch (string ex_info) {
          throw("solution SD(...):\n" + ex_info);
        }
}

solution CG(matrix(*ff)(matrix, matrix, matrix), matrix(*gf)(matrix, matrix, matrix), matrix x0, double h0, double epsilon, int Nmax, matrix ud1, matrix ud2)
{
	try
	{
		solution Xopt;
		//Tu wpisz kod funkcji

		return Xopt;
	}
	catch (string ex_info)
	{
		throw ("solution CG(...):\n" + ex_info);
	}
}

solution Newton(matrix(*ff)(matrix, matrix, matrix), matrix(*gf)(matrix, matrix, matrix),
	matrix(*Hf)(matrix, matrix, matrix), matrix x0, double h0, double epsilon, int Nmax, matrix ud1, matrix ud2)
{
	try
	{
		solution Xopt;
		//Tu wpisz kod funkcji

		return Xopt;
	}
	catch (string ex_info)
	{
		throw ("solution Newton(...):\n" + ex_info);
	}
}

solution golden(matrix(*ff)(matrix, matrix, matrix), double a, double b, double epsilon, int Nmax, matrix ud1, matrix ud2)
{
	try
	{
		solution Xopt;
		//Tu wpisz kod funkcji

		return Xopt;
	}
	catch (string ex_info)
	{
		throw ("solution golden(...):\n" + ex_info);
	}
}

solution Powell(matrix(*ff)(matrix, matrix, matrix), matrix x0, double epsilon, int Nmax, matrix ud1, matrix ud2)
{
	try
	{
		solution Xopt;
		//Tu wpisz kod funkcji

		return Xopt;
	}
	catch (string ex_info)
	{
		throw ("solution Powell(...):\n" + ex_info);
	}
}

solution EA(matrix(*ff)(matrix, matrix, matrix), int N, matrix lb, matrix ub, int mi, int lambda, matrix sigma0, double epsilon, int Nmax, matrix ud1, matrix ud2)
{
	try
	{
		solution Xopt;
		//Tu wpisz kod funkcji

		return Xopt;
	}
	catch (string ex_info)
	{
		throw ("solution EA(...):\n" + ex_info);
	}
}
