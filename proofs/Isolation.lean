import Std

namespace Decimal.Isolation

-- Ascending coefficients. One forward pass over a suffix adds b times
-- the unmodified next entry to each entry, preserving the last.
def pass (b a : Int) : List Int → List Int
  | [] => [a]
  | h :: t => (a + b*h) :: pass b h t

def shift (b : Int) : List Int → List Int
  | [] => []
  | a :: t => pass b a (shift b t)

def eval (x : Int) : List Int → Int
  | [] => 0
  | a :: t => a + x * eval x t

theorem advance (x b a : Int) (t : List Int) :
    eval x (pass b a t) = a + (x+b)*eval x t := by
  induction t generalizing a with
  | nil => simp [pass, eval]
  | cons h t ih =>
    simp only [pass, eval, ih, Int.add_mul, Int.mul_add, Int.mul_assoc,
      Int.mul_left_comm, Int.mul_comm, Int.add_assoc, Int.add_left_comm, Int.add_comm]

theorem translate (x b : Int) (cs : List Int) :
    eval x (shift b cs) = eval (x+b) cs := by
  induction cs with
  | nil => rfl
  | cons a t ih => rw [shift, advance, ih, eval]

-- Homogeneous coordinates t=u/v. With endpoints a/d and b/d the
-- midpoint has numerator a+b over 2d. No division is needed.
def pull (f : Int → Int → Int) (a b d u v : Int) : Int :=
  f (a*v + b*u) (d*(v+u))

theorem left (f : Int → Int → Int) (a b d u v : Int) :
    pull f (2*a) (a+b) (2*d) u v = pull f a b d u (2*v+u) := by
  unfold pull
  congr 1 <;> simp only [Int.add_mul, Int.mul_add, show (2:Int) = 1+1 from rfl, Int.one_mul, Int.mul_one,
    Int.add_assoc, Int.add_left_comm, Int.add_comm]

theorem right (f : Int → Int → Int) (a b d u v : Int) :
    pull f (a+b) (2*b) (2*d) u v = pull f a b d (v+2*u) v := by
  unfold pull
  congr 1 <;> simp only [Int.add_mul, Int.mul_add, show (2:Int) = 1+1 from rfl, Int.one_mul, Int.mul_one,
    Int.add_assoc, Int.add_left_comm, Int.add_comm]

-- Assume Descartes' rule for the transformed polynomial. Roots counts
-- multiplicity. Only zero and one sign change decide the interior.
theorem certify (variations roots extra : Nat)
    (rule : variations = roots + 2*extra) :
    (variations = 0 → roots = 0) ∧ (variations = 1 → roots = 1) := by omega

-- Testing one pending node enqueues two children exactly on a split.
theorem budget (tested pending splits limit : Nat)
    (inv : tested + pending = 1 + 2*splits) (work : pending > 0)
    (room : splits ≤ limit) :
    tested + 1 ≤ 1 + 2*limit ∧
    tested + 1 + (pending-1) = 1 + 2*splits ∧
    tested + 1 + (pending-1+2) = 1 + 2*(splits+1) := by omega

end Decimal.Isolation
