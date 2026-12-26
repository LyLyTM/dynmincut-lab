# dynmincut-lab

Mô hình hữu hạn **chính xác** (số hữu tỉ `Fraction`, thư viện chuẩn thuần)
của bài toán duy trì **global minimum cut** trong đồ thị vô hướng không
trọng số cập nhật cạnh fully dynamic — tự hình thức hoá từ abstract của bài
[Fully Dynamic Exact Minimum Cut in Graphs with Low Edge Connectivity](https://arxiv.org/abs/2612.37916)
(Antoine El-Hayek, Monika Henzinger, David Rasmussen Lolck, Da Wei Zheng,
arXiv:2612.37916, nộp 22/12/2026).

> Chỉ đọc abstract. Thuật toán ngẫu nhiên của bài báo, cận thời gian cập nhật
> `n^{o(1)}` / `n^{O(√ε)}` và mọi khẳng định tiệm cận **không** được tái lập
> ở đây. Mọi con số dưới đây là của mô hình nhỏ tự định nghĩa trong repo:
> census toàn bộ đồ thị `n = 4, 5, 6`, oracle liệt kê mọi phân hoạch, không
> lấy mẫu.

## Mô hình

- Đồ thị `n` đỉnh = bitmask trên `m = n(n−1)/2` cạnh khả dĩ. Một cut là tập
  đỉnh con không rỗng, không toàn bộ (chuẩn hoá chứa đỉnh 0); `λ(G)` là giá
  trị cut nhỏ nhất, tính bằng liệt kê `2^(n−1)−1` phân hoạch, đối chiếu độc
  lập với Stoer–Wagner trên toàn census `n = 4, 5`.
- Một cập nhật **toggle** một cạnh (chèn nếu vắng, xoá nếu có). Mọi cut đổi
  tối đa 1 nên `|λ′ − λ| ≤ 1` — câu hỏi là khi nào λ thật sự đổi, và một cấu
  trúc dữ liệu lười (cache chứng chỉ cũ, sửa cục bộ) sai bao nhiêu.
- **Chứng chỉ witness**: giữ `k` phân hoạch min-cut cũ, cập nhật giá trị của
  chúng trong O(1) mỗi toggle, ước lượng `λ′` bằng giá trị witness nhỏ nhất
  (luôn là cận trên). So với giữ *mọi* phân hoạch min, và với cận bậc tầm
  thường `min(cached, δ′)`.
- Karger contraction với xác suất thành công **exact** bằng DP trên phân
  hoạch tập; đối thủ toggle (BFS, kể cả bản *stealth* giữ λ không đổi suốt
  đường); random walk toggle trên toàn bộ không gian đồ thị `n = 4` với thời
  gian chạm exact; chứng chỉ cận dưới bằng packing cây khung rời cạnh;
  sparsification lấy mẫu cạnh; biến thể đa đồ thị.

## Phát hiện chính (exact)

- **λ gần như luôn bằng bậc nhỏ nhất δ**: `P(λ = δ)` = 0,9531 (n=4), 0,9609
  (n=5), 0,9745 (n=6). Min cut duy nhất chỉ ~48–50% đồ thị; số phân hoạch
  min trung bình ~2,1–2,2, và đồ thị liên thông đạt tối đa đúng cận Dinitz
  `n(n−1)/2` (chu trình chạm cận ở mọi n đã xét). Khoảng cách tới giá trị cut
  phân biệt thứ hai bằng 1 ở 905/1023 đồ thị n=5 — phổ cut rất "phẳng" ngay
  trên λ.
- **Chèn và xoá bất đối xứng theo λ** (n=5): xác suất λ đổi khi chèn giảm
  theo λ (0,5051 tại λ=0 → 0,3974 tại λ=1 → 0,2368 tại λ=2), còn khi xoá
  tăng đơn điệu (0 tại λ=0 → 0,4149 → 0,6159 → 0,8571 → 1 tại λ=4). Chế độ
  liên thông cạnh thấp của bài báo chính là chế độ mà *chèn* dễ làm λ nhảy
  nhất và *xoá* gần như vô hại; ở λ cao thì ngược lại hoàn toàn.
- **Giữ mọi phân hoạch min thì sửa cục bộ là exact** (định lý, kiểm chứng
  10.240/10.240 cặp đồ thị–cạnh n=5, cả chèn lẫn xoá): λ đổi tối đa 1 và họ
  witness đầy đủ quyết định được cả hai chiều. Cái giá là kích thước họ:
  trung bình 2,2021 nhưng tối đa 15 (đồ thị rỗng). Cắt họ xuống `k` phần tử
  đầu: sai (ước lượng cao hơn thật) 26,29%/21,72% (chèn/xoá) với k=1,
  12,70%/9,80% với k=2, 3,81%/4,26% với k=3.
- **Cận bậc tầm thường gần như miễn phí mà cứu gần hết**: `min(cached, δ′)`
  với một witness duy nhất giảm sai số xuống 1,02% (chèn) / 2,93% (xoá) —
  tốt hơn giữ 3 witness, vì λ = δ ở ~96% đồ thị. Bất đối xứng đảo chiều:
  với cận bậc, xoá sai nhiều hơn chèn.
- **Cạnh tới hạn**: một cạnh hiện diện mà xoá làm λ giảm ⟺ nó nằm trong một
  min cut nào đó; một cạnh vắng mà chèn làm λ tăng ⟺ nó cắt *mọi* min cut
  (kiểm chứng toàn census). Hai tỉ lệ bằng nhau exact, 53/128 = 0,4141
  (n=5), qua song ánh toggle — nhưng điều kiện kiểm tra thì một phía là
  "tồn tại", phía kia là "với mọi".
- **Karger tốt hơn cận sách giáo khoa khoảng 3 lần ở đồ thị tệ nhất**: xác
  suất thành công exact trung bình trên đồ thị liên thông 0,7737 (n=4),
  0,6407 (n=5), 0,5422 (n=6); tệ nhất 1/2, 9/35, 191/924 so cận
  `2/(n(n−1))` = 1/6, 1/10, 1/15 — không đồ thị nào dưới cận. Chu trình
  thành công với xác suất đúng 1 (mọi kết quả co đều là min cut), đồ thị đầy
  đủ 0,8000/0,7381/0,7199.
- **Đối thủ lừa witness cache rất nhanh**: sai số ≥1 đạt được trong 1 toggle
  ở 534/1024 đồ thị n=5, ≤2 toggle ở 954/1024; sai số ≥m cần m hoặc m+1
  toggle ở ~93% đồ thị. Đồ thị khó lừa nhất là K4 cộng một đỉnh cô lập
  (4 toggle cho sai số 1). Bản *stealth* — λ không đổi ở mọi đồ thị trung
  gian — gần như không khó hơn (508/1024 trong 1 toggle), và chỉ đúng một
  đồ thị n=5 không lừa stealth được: K5, nơi mọi toggle đều đổi λ.
- **Random walk toggle**: từ K4 tới khi mất liên thông kỳ vọng 512/69 ≈
  7,4203 toggle; từ đồ thị rỗng tới liên thông 269/53 ≈ 5,0755, tới λ ≥ 2
  là 449/29 ≈ 15,4828; λ của chu trình 4 đỉnh đổi sau kỳ vọng 24/17 ≈
  1,4118 toggle. Chính sách rebuild witness mỗi T toggle: ngay ở tuổi 1 đã
  sai 27,08% (n=4), sai số kỳ vọng tăng đơn điệu theo tuổi và bão hoà quanh
  0,81 với xác suất sai ~0,62 — cache cũ không tự lành.
- **Chứng chỉ packing cây**: `packing ≤ λ` (mỗi cây cắt mọi cut), và khoảng
  cách bằng 0 ở 801/1024 đồ thị n=5 (gap 1: 222, gap 2: đúng 1 đồ thị).
  Khoảng chứng chỉ `[packing(G′), cached]` sau một toggle chứa λ′ luôn, bề
  rộng 0 — tức chứng nhận exact mà không tính lại toàn bộ — ở
  5.880/10.240 cặp, bề rộng ≤1 ở 96,7%.
- **Whitney cứng ở n nhỏ**: không đồ thị n=5 nào có `κ < λ < δ` đồng thời
  (0/1024); bất đẳng thức strict chỉ xuất hiện ở đúng hai bộ ba
  `(κ,λ,δ) = (0,0,1)` (40 đồ thị) và `(1,2,2)` (15 đồ thị).
- **Lấy mẫu cạnh phá λ thô bạo**: giữ mỗi cạnh với xác suất q=9/10 vẫn chỉ
  bảo toàn λ ở 62,20% đồ thị λ≥2 (n=5); q=3/4 còn 26,52%, q=1/2 còn 3,66%.
  Vì λ = δ gần như luôn, chỉ cần đỉnh bậc nhỏ nhất mất một cạnh là λ sụp —
  sparsification ngây thơ không phải đường tắt cho min cut exact.
- **Đa đồ thị** (bội số cạnh 0..2, n=4, 729 đồ thị): một bước ±1 ngẫu nhiên
  trên một cạnh đổi λ với xác suất đúng 14/27 ≈ 0,5185.

## Chạy

```bash
python3 -m unittest discover -s tests   # 30 test exact
python3 -m benchmarks.run_benchmarks     # 10 bảng, ~49 giây
```

## English summary

Exact finite models of fully dynamic exact global minimum cut: full
censuses of all graphs on n = 4, 5, 6 vertices, a partition-enumeration
oracle cross-checked against Stoer–Wagner, and single-edge toggles as
updates. λ equals the minimum degree in 95–97% of graphs; insertions move
λ most at low λ while deletions move it most at high λ; keeping *all*
minimum partitions makes O(1) cached-witness repair exact (mean family
2.2, max 15), one witness overestimates on 26.3%/21.7% of insert/delete
pairs, and the trivial degree bound min(cached, δ′) cuts that to
1.0%/2.9%; deletion- and insertion-critical edge fractions are both
exactly 53/128 at n = 5; Karger's exact success probability averages
0.77/0.64/0.54 with worst case ~3× the textbook 2/(n(n−1)) bound and
exactly 1 on cycles; an adversary fools a never-recomputed witness by ≥1
within ≤2 toggles on 954/1024 graphs at n = 5, almost as easily in
stealth mode with λ held constant; toggle random-walk hitting times and
rebuild-policy errors are exact Fractions; tree-packing lower-bound
certificates are tight on 78% of graphs and the interval
[packing, cached] certifies λ′ exactly after 57.4% of toggles; no n = 5
graph has κ < λ < δ; naive edge sampling destroys λ (q = 0.9 keeps it
only 62.2% of the time at λ ≥ 2). Inspired by arXiv:2612.37916 (abstract
only; the paper's algorithm and asymptotic bounds are not reproduced).
