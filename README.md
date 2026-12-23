# rainbowpath-lab

Phòng thí nghiệm chính xác quy mô nhỏ cho **điều kiện kiểu Ore cho
đường rainbow trong bộ sưu tập đồ thị**: có `n−1` đồ thị
`G₁,…,G_{n−1}` trên cùng `n` đỉnh (mỗi đồ thị một "màu"), một đường
là *rainbow* nếu các cạnh của nó gán được các màu phân biệt sao cho
cạnh thuộc đồ thị màu tương ứng. `σ₂(G)` là tổng bậc nhỏ nhất của hai
đỉnh không kề nhau. Tái dựng tường minh từ abstract của
[arXiv:2612.37283](https://arxiv.org/abs/2612.37283)
(*Ore-type conditions for rainbow paths in graph collections*,
Xiaoxue Zhang, Lihua You, nộp 22/12/2026).

> Chỉ đọc abstract: phân loại mọi bộ sưu tập `σ₂ ≥ n−2` không có
> đường Hamilton rainbow, xác định các cặp đỉnh không nối được khi
> `σ₂ ≥ n`, hệ quả kiểu Ore cho chu trình Hamilton rainbow, và phân
> loại tính rainbow panconnected khi `σ₂ ≥ n+⌊n/2⌋−2` của tác giả
> **không** được tái lập ở đây (abstract không nêu danh sách ngoại lệ
> hay giả thiết chính xác của hệ quả chu trình). Lab tự dựng lại các
> đối tượng, census chính xác tại `n=4`, và kiểm chứng các ngưỡng ở
> các họ cấu trúc/tìm kiếm cục bộ `n=5–10`.

## Mô hình

- Đồ thị = mặt nạ bit trên danh sách cạnh; bộ sưu tập = bộ `n−1` mặt
  nạ. `σ₂` của đồ thị đầy đủ là `∞` (không có cặp không kề).
- Đường Hamilton rainbow dùng đúng mỗi màu một lần. *Rainbow
  panconnected*: mọi cặp `x,y` nối được bằng đường rainbow có mọi số
  đỉnh từ độ dài đường rainbow ngắn nhất tới `n` (định nghĩa abstract).
- Điểm mấu chốt: bộ sưu tập **giống hệt nhau** (`G_i = H` mọi `i`) thì
  rainbow ≡ đường thường trong `H`, vì đường có tối đa `n−1` cạnh nên
  luôn gán được màu phân biệt. Màu chỉ cắn khi các đồ thị khác nhau.

## Cách tính chính xác

- **DP** trạng thái `(mặt nạ đỉnh, đỉnh cuối, mặt nạ màu)` từ mỗi
  đỉnh đầu: đếm đường rainbow kèm cách gán màu, cặp đầu mút Hamilton,
  tập độ dài đường theo cặp, vi phạm panconnected. Đối chiếu oracle
  hoán vị đỉnh × gán màu trong test.
- **Census `n=4`** toàn bộ `64³ = 262.144` bộ có thứ tự (tính qua đại
  diện không thứ tự màu với trọng số đa thức).
- Họ cấu trúc: join `K_k + I_{n−k}` giống hệt/xoay vòng, phân rã
  1-factorisation của `K_n`, `K_n` trừ matching xoay, bộ ngẫu nhiên có
  seed, tìm kiếm cục bộ phá cặp đầu mút với proxy liên tục
  `−log₁₀(1+#đường Hamilton rainbow)`.
- Thư viện chuẩn thuần, không phụ thuộc ngoài.

## Phát hiện chính (benchmark 8 bảng)

- **Census `n=4`: đúng 17 ngoại lệ ở ngưỡng `σ₂ ≥ n−2 = 2`** trong
  91.125 bộ, và **0 ngoại lệ khi `σ₂ ≥ 3`**: 4 bộ giống hệt tam giác
  + đỉnh cô lập, 4 bộ giống hệt sao `K₁,₃`, 3 bộ giống hệt perfect
  matching, và 6 hoán vị của **ba perfect matching phân biệt**
  (1-factorisation của `K₄`). Ngoại lệ cuối là thuần màu: hợp là `K₄`
  đầy đủ, nhưng cạnh đầu và cạnh cuối của đường 4 đỉnh rời nhau nên
  cùng một matching, cùng màu — rainbow không thể. Ở `σ₂ ≥ 2` còn
  4.203 bộ hợp panconnected mà không rainbow panconnected; ở
  `σ₂ ≥ 3` con số này là **0** (9.367 = 9.367) — tương đương
  panconnected đã đúng dưới ngưỡng `4` của abstract tại `n=4`, và
  324 bộ nối được mọi cặp Hamilton nhưng vẫn không panconnected
  (thiếu độ dài trung gian).
- **Cặp đầu mút thiếu**: `n=4, σ₂ ≥ 4 = n` thiếu tối đa 2/6 cặp
  (42 bộ thiếu 1, 3 bộ thiếu 2 — bộ giống hệt `C₄`, thiếu đúng hai
  cặp đường chéo); `σ₂ ≥ 3` đã có 12 bộ thiếu 4 cặp. Họ join giống hệt
  cho cơ chế tổng quát: `σ₂ = 2k`, đường Hamilton tồn tại iff
  `n−k ≤ k+1`; tại `n=6, k=3` (`σ₂ = 6 = n`) thiếu đúng 3 cặp
  clique–clique, tại `n=8, k=4` thiếu 6 cặp clique–clique, tại
  `n=5, k=2` chỉ 3/10 cặp nối được.
- **Màu cắn mạnh hơn mật độ**: 1-factorisation của `K_n` (`σ₂ = 2`,
  hợp đầy đủ) không có đường Hamilton rainbow tại cả `n=4` **và
  `n=6`**, nhưng có tại `n=8` (thiếu 7/28 cặp, 168 đường) và `n=10`
  (thiếu 9/45 cặp, 2.376 đường); hợp hai matching liên tiếp
  (`σ₂ = 4`) đã panconnected tại `n=6,8`. Xoay vòng họ join
  (`σ₂ = 2k` không đổi, cạnh thiếu di chuyển giữa các màu) biến bộ
  không-có-đường-Hamilton thành panconnected ngay từ `k=1`
  (`n=6, σ₂ = 2`: giống hệt sao thì chết, sao xoay tâm thì
  panconnected).
- **Ngẫu nhiên thì ngưỡng Ore xa mới cần**: `n=6, p=0,2` đã 83% có
  đường Hamilton rainbow (hợp 95,5%) trong khi `σ₂` nhỏ nhất trung
  bình ≈ 0,01; rainbow panconnected chuyển pha quanh `p ≈ 0,3`
  (43,5%) tới `0,4` (87%). `n=8, p=0,15` đã 93%.
- **Tìm kiếm cục bộ**: gieo họ join rồi đột biến giữ sàn `σ₂`, số cặp
  thiếu tốt nhất tìm được là 7/10 tại `n=5` sàn 3–4 (0 tại sàn 5),
  15/15 tại `n=6` sàn 4, 6/15 tại sàn 6, 15/21 tại `n=7` sàn 5–6
  (0 tại sàn 7 trong ngân sách tìm kiếm — quan sát có ngân sách,
  không phải khẳng định). Proxy đếm đường là chi tiết chịu lực: tìm
  kiếm chỉ nhìn số cặp thiếu thì kẹt ở đồ thị đầy đủ.
- **Panconnected gần ngưỡng**: tại `n=5, σ₂ = 4` = ngưỡng abstract
  trừ 1, họ join với tập độc lập ngẫu nhiên cho 7/200 bộ hợp
  panconnected mà không rainbow panconnected (ví dụ tường minh trong
  test: ba màu tập độc lập `{0,1,2}`, một màu `{1,2,3}`, vi phạm duy
  nhất cặp `(3,4)` thiếu độ dài 5) — ngưỡng không hạ được tại `n=5`.
  Tại `n=6, σ₂ = 6` và `n=7, σ₂ = 6` họ này cho 0 bộ như vậy trong
  mẫu đo.
- **Chu trình analogue** (bộ `n` đồ thị, giả thiết chính xác của hệ
  quả trong abstract không được nêu): giống hệt chu trình `C_n` có
  chu trình Hamilton rainbow mọi `n=5,6,7` dù `σ₂ = 4`; giống hệt
  join `K_{n/2}+I_{n/2}` có tại `n=6` (xen kẽ) nhưng không tại
  `n=5,7` (`σ₂ = 4,6`).

## Chạy

```bash
python3 -m unittest discover -s tests   # 22 test đối chiếu oracle
python3 -m benchmarks.bench             # 8 bảng benchmark (~50 giây)
```

## English summary

Exact small-scale laboratory for Ore-type conditions for rainbow
paths in graph collections, rebuilt explicitly from the abstract of
arXiv:2612.37283. A collection of n−1 graphs on n vertices, rainbow
paths using distinct colours, sigma_2 degree-sum conditions, and
rainbow panconnectedness are computed exactly by a (vertex mask, last
vertex, colour mask) DP cross-checked against permutation oracles.
The full n=4 census (64^3 collections) finds exactly 17 exceptions at
sigma_2 >= n−2 — identical triangle-plus-isolated, star, and perfect
matching collections, plus the six orderings of the 1-factorisation
of K4, a pure colour obstruction whose union is complete — and none
at sigma_2 >= 3, where rainbow and union panconnectedness already
coincide. Join families, 1-factorisations of K6/K8/K10 (no rainbow
Hamiltonian path at n=6 despite a complete union), rotated joins,
random collections, seeded local search, and a rainbow Hamiltonian
cycle analogue probe the abstract's three thresholds at n=5–10.
Standard library only.

## Giấy phép

MIT — xem `LICENSE`.
