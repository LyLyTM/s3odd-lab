# s3odd-lab — Bài toán cực trị S₃ hình học lồi bậc lẻ

Mô phỏng chính xác bài báo **Qiaoling Lin, "The odd-order convex
geometric S₃ extremal problem"** (arXiv:2612.28583v1, nộp 17/12/2026).

Đỉnh `v₀…v_{n-1}` của đa giác lồi nghiêm ngặt theo thứ tự vòng. Hai tam
giác tạo thành `S₃` nếu chung đúng một đỉnh và hai cạnh đối diện đỉnh đó
cắt nhau thật sự. Họ tam giác không chứa `S₃` lớn nhất có kích thước

```
ex(n) = (n-1)(n-2)/2 + 1     (n lẻ ≥ 5, Theorem 1.1)
ex(n) = n(n-2)/2             (n chẵn ≥ 4, Füredi–Mubayi–O'Neill–Verstraëte)
```

và với `n` lẻ, mọi họ cực trị đều là ảnh dihedral (quay/phản xạ nhãn
đỉnh) của một trong ba dạng ở Definition 1.2: **A** chia ngưỡng
(threshold split, không tam giác type-0), **B** trao đổi đơn (một tam
giác type-0 `E_k = {v₀,v₂,v_k}` đổi lấy một trang sách), **C** trao đổi
đôi (hai tam giác type-0 liên tiếp). Tam giác *type-j* chứa `j` cạnh
biên đa giác; type-2 là "tai" (ear), type-1 thuộc duy nhất một "sách"
(book) trên cạnh biên của nó, type-0 không chứa cạnh biên nào.

## Cài đặt những gì

Chính xác tuyệt đối, thư viện chuẩn thuần (số nguyên/tập hợp/bitmask):

- Liệt kê mọi tam giác, phân loại type, kiểm tra `S₃` bằng xen kẽ đầu
  mút dây cung (Lemma 2.1), đồ thị xung đột/tương thích dạng bitmask.
- Ba dạng cực trị A/B/C đúng Definition 1.2 và xây dựng n chẵn (sách
  của một matching đầy đủ); kiểm chứng kích thước, tính S₃-free và
  trao đổi `(p, z)` của Proposition 8.1 (`p` = số trang không-tai,
  `z` = số tam giác type-0, `p + z = mN` với `n = 2m+1`, `N = n-4`).
- **Giải chính xác**: bỏ tai (tai không bao giờ xung đột, Lemma 2.2),
  branch-and-bound clique cực đại kiểu Tomita trên đồ thị tương thích,
  gieo cận dưới bằng kích thước xây dựng — chứng minh không họ nào lớn
  hơn và liệt kê **toàn bộ họ cực trị có nhãn** tới `n = 13` (lẻ) và
  `n = 14` (chẵn).
- **Kiểm chứng phân loại Theorem 1.3**: tập họ cực trị liệt kê được so
  với hợp các ảnh dihedral của A/B/C; dạng chuẩn tắc (canonical) theo
  quỹ đạo dihedral, cấu trúc quỹ đạo/ổn định tử của từng tham số.
- Sổ sách của chứng minh: hồ sơ sách `u_i`, khuyết trang `d = mN - p`,
  độ chùng liên kết (2.2), chiều cao cắt `h_i` của Lemma 2.5, dãy giảm
  (descending runs), các bất đẳng thức `r ≤ m`, `p ≤ rN`, `z ≤ d`,
  `2p + 3z ≤ nN`.
- Đếm chính xác họ gần cực trị (kích thước `ex-1`, `ex-2`), **số bão
  hòa** (họ S₃-free cực đại theo bao hàm nhỏ nhất) bằng
  branch-and-bound phủ, bậc xung đột theo type (trung bình `Fraction`).

Ghi rõ là heuristic (có seed): họ cực đại greedy thứ tự ngẫu nhiên và
iterated local search với hoán đổi (1,2) ở `n` lớn hơn.

## Phát hiện chính (benchmark 15 bảng, ~30 giây; 27 test, ~3 giây)

- **Theorem 1.1 + 1.3 khớp tuyệt đối tới n = 13**: `ex = 7, 16, 29, 46,
  67` cho `n = 5, 7, 9, 11, 13`; số họ cực trị có nhãn là `5, 35, 90,
  165, 260` và tập liệt kê được **bằng đúng** hợp ảnh dihedral của
  A/B/C ở mọi `n` này — không họ cực trị lạ nào ngoài phân loại.
- **n chẵn cứng hoàn toàn**: `n = 6…14` chỉ có đúng **2** họ cực trị có
  nhãn — hai matching sách đầy đủ. Trong khi n lẻ số họ tăng nhanh và
  đa dạng theo `z`: n = 13 có 117 họ dạng A (`z=0`), 104 dạng B
  (`z=1`), 39 dạng C (`z=2`).
- **Tham số sụp đổ theo cặp**: bài báo lưu ý tham số trong một dạng
  không duy nhất modulo dihedral — đo được chính xác: A/B ghép cặp
  `p ↔ n+2-p`, C ghép cặp `k ↔ n+1-k`. Mọi quỹ đạo có cỡ `2n`, trừ
  quỹ đạo A ở hai đầu (`t = 3`, `t = n-1` — xây dựng cổ điển) và quỹ
  đạo C ở giữa khi tồn tại, có cỡ `n` (ổn định tử phản xạ cấp 2).
  n = 13: 21 tham số sụp thành 11 quỹ đạo, tổng có nhãn 260.
- **Sổ sách chứng minh chạm biên ở họ cực trị**: mọi dạng đều có
  `r = m` dãy giảm; dãy đôi là dãy giảm trừ hai đầu dạng A (đúng hai
  trường hợp Mục 4.1/4.2 của bài báo). Độ chùng liên kết (2.2) tập
  trung gần như toàn bộ ở hai đỉnh lõi `v₀, v₂` (11–12/13 đỉnh chặt ở
  n = 13), cộng đúng 1 ở đầu mút sách bị xóa trang của B/C. Chiều cao
  cắt có dạng bậc thang cứng: `N` ở sách đầy, `0` ở sách rỗng,
  `h₁ = t-3` ở lõi.
- **Họ ngẫu nhiên xa cực trị nhưng bất đẳng thức vẫn sắc từng chỗ**:
  greedy cực đại trung bình chỉ `0,65·ex` (n = 15) giảm còn `0,50·ex`
  (n = 25); iterated local search 300 vòng đạt `0,81–0,88·ex` ở
  n = 13–17 và tệ hơn ở n lớn — cấu trúc cực trị (matching sách đầy)
  rất khó tìm bằng tìm kiếm cục bộ. Ngược lại trên 200 họ greedy,
  `max r = m` và `max p/(rN) = 1` vẫn đạt được, còn `z - d` âm sâu
  dần (−16 ở n = 15): bất đẳng thức quyết định `z ≤ d` chỉ chặt gần
  cực trị.
- **Gần cực trị đông hơn cực trị hàng trăm lần**: số họ kích thước
  `ex-1` là 301 / 1.770 / 5.709 và `ex-2` là 1.099 / 16.776 / 95.898
  cho n = 7 / 9 / 11 (so với 35 / 90 / 165 họ cực trị).
- **Số bão hòa**: họ cực đại theo bao hàm nhỏ nhất có kích thước
  `7, 8, 11, 14, 16` cho n = 5…9 — ở n = 5 bão hòa = cực trị, từ
  n = 7 tỉ lệ sat/ex giảm 0,69 → 0,55 (n = 9); ví dụ bão hòa nhỏ nhất
  dùng nhiều tam giác type-0 (5/7 tam giác không-tai ở n = 9), ngược
  hẳn họ cực trị (`z ≤ 2`).
- **Bậc xung đột có công thức sạch**: trung bình bậc xung đột của tam
  giác type-0 là đúng `(n-2)(n-3)/2`, type-1 bằng `2/3` của số đó,
  tai bằng 0 (kiểm chứng n = 7…15); nhưng độ trải trong type-1 rộng
  (n = 13: 18…50) nên bậc không quyết định được họ cực trị.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 27 test
python3 benchmarks/bench_s3odd.py          # 15 bảng
```

## English summary

Exact simulation of Lin, *The odd-order convex geometric S₃ extremal
problem* (arXiv:2612.28583). Two triangles in a strictly convex n-gon
form S₃ if they share exactly one vertex and the opposite sides cross;
for odd n ≥ 5 the largest S₃-free family has (n−1)(n−2)/2 + 1 triangles
and every extremal family is a dihedral image of the threshold-split /
single-exchange / double-exchange forms A/B/C. This lab enumerates all
triangles and the conflict graph as bitmasks, builds the three forms,
and solves the extremal problem exactly by seeded Tomita-style maximum
clique branch-and-bound on the compatibility graph (ears removed):
ex = 7, 16, 29, 46, 67 with 5, 35, 90, 165, 260 labelled extremal
families for n = 5…13, matching the dihedral union of A/B/C exactly
(Theorem 1.3 verified computationally), while even n = 6…14 have
exactly 2 labelled extremals. Parameters collapse in pairs
(p ↔ n+2−p for A/B, k ↔ n+1−k for C); all orbits have size 2n except
the endpoint-A and middle-C orbits of size n. Also: book/cut-height
bookkeeping of the proof (r = m descending runs, link slack concentrated
at the two core vertices), exact near-extremal counts, saturation
numbers 7, 8, 11, 14, 16 for n = 5…9, conflict-degree means
(n−2)(n−3)/2 (type-0) and two thirds of that (type-1), and seeded
greedy/local-search heuristics reaching only ~0.5–0.88 of ex at larger
n. Standard library only; 27 tests, 15 benchmark tables.
