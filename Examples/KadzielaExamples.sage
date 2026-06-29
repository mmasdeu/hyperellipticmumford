K = Qp(5, 100, print_mode='val-unit')
_.<x> = K[]

KadzielaDataDic = {\
     1 : {'f' :  x^5 - 326*x^4 + 1052*5^2*x^3 - 5914*5^2*x^2 + 39*5^5*x,\
          'g1' : Matrix(K,[[-375001*5,938432*5],[2,78116]]),\
          'g2' : Matrix(K,[[928593*5^3,95939*5^3],[2,839746]]),\
          'P' :  Matrix(K,[[-661001*5^2, -486614*5^2],[-486614*5^2, 46676*5^6]])},
     2 : {'f' :  x^5 - 1126*x^4 + 14519*5^2*x^3 - 1395074*5^2*x^2 + 55224*5^4*x,\
          'g1' : Matrix(K,[[-481331*5,-322158*5],[2,-453534]]),\
          'g2' : Matrix(K,[[-480457*5^2,960914*5^2],[2,-292679]]),\
          'P' :  Matrix(K,[[13734*5^2, 23926*5^2],[23926*5^2, 69326*5^4]])},
     3 : {'f' :  x^5 - 34876*x^4 + 69609*5^3*x^3 - 567866*5^4*x^2 + 4432*5^7*x,\
          'g1' : Matrix(K,[[548603*5^2,338894*5^2],[2,43196]]),\
          'g2' : Matrix(K,[[232706*5^3,-465412*5^3],[2,-208629]]),\
          'P' :  Matrix(K,[[193531*5^4, 913819*5^4],[913819*5^4, -895176*5^6]])},
     4 : {'f' :  x^5 - 11250626*x^4 - 163599*5^4*x^3 + 9966639*5^6*x^2 + 8342073*5^16*x,\
          'g1' : Matrix(K,[[968583*5^3,-652916*5^3],[2,-20879]]),\
          'g2' : Matrix(K,[[-84456*5^10,168912*5^10],[2,-4]]),\
          'P' :  Matrix(K,[[-294049*5^6, -132671*5^6],[-132671*5^6, -238496*5^20]])},
     5 : {'f' :  x^5 + 1624999*x^4 + 4424271*5^6*x^3 + 18836006*5^10*x^2 - 13455749*5^22*x,\
          'g1' : Matrix(K,[[-543576*5^5,-378473*5^5],[2,543746]]),\
          'g2' : Matrix(K,[[-599148*5^12,-754829*5^12],[2,-4]]),\
          'P' :  Matrix(K,[[809529*5^10, 85486*5^10],[85486*5^10, -119224*5^24]])},
     6 : {'f' :  x^5 - 209060401*x^4 + 18131925775313*5^4*x^3 - 7291674407447953921259*5^2*x^2 + 291666958165992716034*5^4*x,\
          'g1' : Matrix(K,[[704404*5,-754828*5],[2,-384234]]),\
          'g2' : Matrix(K,[[423453*5^2,-846906*5^2],[2,820696]]),\
          'P' :  Matrix(K,[[41994*5^2, 56706*5^2],[56706*5^2, 29006*5^4]])}
                    }

def KadzielaData(i):

     if i not in [1,2,3,4,5,6]:
          raise ValueError("i should be one of 1,2,3,4,5,6")

     get_Kadz_data = lambda v : (v['f'], v['g1'], v['g2'], v['P'])

     return get_Kadz_data(KadzielaDataDic[i])

def our_data(X):

     b0,a1,b1 = X.fixed_points()

     s0 = Matrix(K,[[b0,0],[2,-b0]])
     s1 = Matrix(K,[[a1+b1,-2*a1*b1],[2,-(a1+b1)]])
     sinf = Matrix(K, [[1,-2],[0,-1]])

     G1 = s1*sinf
     G2 = s0*sinf

     G1_lowprec = G1.apply_map(lambda x : x.add_bigoh(35))
     G2_lowprec = G2.apply_map(lambda x : x.add_bigoh(35))
     Q = X.periods(m, gens = (G1_lowprec,G2_lowprec)) # A bug in "word_problem" requires lowering precision
     Q = Q.apply_map(lambda x : x.trace() / x.parent().degree())

     return G1, G2, Q

################################################################################

set_verbose(1)
L.<π> = K.extension(x^2-5)
m = 40

################################################################################

f, g1, g2, P = KadzielaData(1)
X = MumfordCurve(f, base=K, Cp=L)
X.initialize_groups(m)
G1, G2, Q = our_data(X)

(G1 - g1).apply_map(lambda x : x.add_bigoh(9))
(G2 - g2).apply_map(lambda x : x.add_bigoh(9))
(Q - P).apply_map(lambda x : x.add_bigoh(11))

################################################################################

f, g1, g2, P = KadzielaData(2)
X = MumfordCurve(f, base=K, Cp=L)
X.initialize_groups(m)
G1, G2, Q = our_data(X)

(G1 - g1).apply_map(lambda x : x.add_bigoh(9))
(G2 - g2).apply_map(lambda x : x.add_bigoh(9))
(Q - P).apply_map(lambda x : x.add_bigoh(9))

################################################################################

f, g1, g2, P = KadzielaData(3)
X = MumfordCurve(f, base=K, Cp=L)
X.initialize_groups(m)
G1, G2, Q = our_data(X)

(G1 - g1).apply_map(lambda x : x.add_bigoh(9))
(G2 - g2).apply_map(lambda x : x.add_bigoh(10))
(Q - P).apply_map(lambda x : x.add_bigoh(12))

################################################################################

f, g1, g2, P = KadzielaData(4)
X = MumfordCurve_from_polynomial(f, base=K, Cp=L)
X.initialize_groups(m)
G1, G2, Q = our_data(X)

(G1 - g1).apply_map(lambda x : x.add_bigoh(9))
(G2 - g2).apply_map(lambda x : x.add_bigoh(10))
(Q - P).apply_map(lambda x : x.add_bigoh(15))

################################################################################

f, g1, g2, P = KadzielaData(5)
X = MumfordCurve_from_polynomial(f, base=K, Cp=L)
X.initialize_groups(m)
G1, G2, Q = our_data(X)

(G1 - g1).apply_map(lambda x : x.add_bigoh(10))
(G2 - g2).apply_map(lambda x : x.add_bigoh(12))
(Q - P).apply_map(lambda x : x.add_bigoh(19))

################################################################################

f, g1, g2, P = KadzielaData(6)
X = MumfordCurve(f, base=K, Cp=L)
X.initialize_groups(m)
G1, G2, Q = our_data(X)

(G1 - g1).apply_map(lambda x : x.add_bigoh(9))
(G2 - g2).apply_map(lambda x : x.add_bigoh(10))
(Q - P).apply_map(lambda x : x.add_bigoh(9))