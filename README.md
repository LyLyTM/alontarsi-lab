# alontarsi-lab

Mô hình exact quy mô nhỏ (thư viện chuẩn thuần, số nguyên exact) của
**số Alon–Tarsi** của một đồ thị: với đa thức đồ thị
`P_G = prod_{(u,v) in E} (x_u - x_v)`, `AT(G)` là số nguyên dương `k`
nhỏ nhất sao cho `P_G` có một đơn thức hệ số khác 0 mà mọi số mũ đều
nhỏ hơn `k`. Theo Combinatorial Nullstellenssatz, `AT(G) <= k` kéo theo
`G` là `k`-choosable và `k`-paintable.

Cảm hứng từ abstract arXiv:2612.37083 — *The Alon--Tarsi number of
planar graphs without adjacent triangles* (Chenglong Deng, Xuding Zhu,
nộp 22/12/2026): `AT(G) <= 4` cho mọi đồ thị phẳng không có hai tam
giác kề nhau, kéo theo 4-choosable (phỏng đoán Wang–Lih) và
4-paintable. Lab này **chỉ đọc abstract**, không tái lập chứng minh.
Cơ chế được hình thức hoá exact ở quy mô nhỏ: khai triển đa thức đồ
thị bằng dict tuple số mũ → hệ số nguyên, đối chiếu đẳng thức định
hướng, census mọi đồ thị con bao trùm của các đồ thị phẳng mẫu tách
theo tam giác kề, census list coloring theo palette, và giải game
paintability bằng minimax exact.

## Chạy

```bash
python3 -m unittest discover -s tests   # 21 test, ~37 giây
python3 benchmarks/benchmark.py         # 10 bảng exact, ~92 giây
```

## Phát hiện chính (mô hình tự đặt, exact)

- **Census đồ thị con của đồ thị phẳng mẫu khớp định lý abstract**:
  mọi đồ thị con bao trùm của lưới 3×3 (4.096), bát diện (4.096),
  W7 (4.096), W8 (16.384) và lưới 3×3 tam giác hoá (65.536) đều có
  `AT <= 4`; mạnh hơn, mọi đồ thị con **không tam giác kề** trong các
  census này có `AT <= 3`. `AT = 4` xuất hiện đúng **một lần** trong
  16.384 đồ thị con của W8 — chính W8, và nó có tam giác kề. Trong
  lưới tam giác hoá, cả 11.375 đồ thị con có tam giác kề đều có
  `AT` đúng bằng 3: tam giác kề không tự nó đẩy AT lên.
- **Bát diện là phản ví dụ cho trực giác "tam giác kề thì AT cao"**:
  đầy tam giác kề nhưng `AT = chi = 3`, và đơn thức chứng kiến là
  **duy nhất** trong 865 đơn thức (mọi số mũ < 3). K4,4 cũng có đúng
  một đơn thức chứng kiến trong 16.145 đơn thức, hệ số 90.
- **Moser spindle đạt cận 4**: `AT = chi = paint = 4`, suy biến 3,
  không 3-choosable (4 gán list xấu đã xuất hiện với palette chỉ 4
  màu trong census 16.384 gán). Nhưng nó **có** tam giác kề (đường
  chéo mỗi hình thoi), nên không phải ví dụ chặt cho lớp không tam
  giác kề của abstract.
- **AT so với chi trên mọi đồ thị có nhãn**: n=5 (1.024 đồ thị) và
  n=6 (32.768 đồ thị), `AT` luôn bằng `chi` hoặc `chi + 1`; trường
  hợp `AT = chi + 1` chỉ xảy ra ở đồ thị hai phía (10/1.024 ở n=5,
  655/32.768 ở n=6, đều là `(chi, AT) = (2, 3)`). Không đồ thị nào
  n <= 6 có `AT >= chi + 2`.
- **Đồ thị hai phía đầy đủ nhảy AT vì đếm cạnh**: `K2,2` AT=2, mọi
  `K2,b` (b>=3), `K3,3`, `K3,4`, `K4,4` AT=3, nhưng `K5,5` AT=4 vì
  `m = 25 > 2n = 20` — cận đếm `AT >= ceil(m/n) + 1` là chặt ở đây,
  trong khi `chi` vẫn bằng 2. Bánh xe quyết định bởi chẵn lẻ vành:
  vành lẻ `AT = chi = 4`, vành chẵn `AT = chi = 3`.
- **Đẳng thức định hướng và triệt tiêu hệ số**: hệ số của `x^d` bằng
  (#định hướng chẵn − #định hướng lẻ) có outdegree `d`, kiểm chứng
  exact trên mọi họ mẫu. Đồ thị hai phía **không triệt tiêu chút
  nào**: `sum |hệ số| = 2^m` exact (dấu đơn thức bị ép bởi phân
  hoạch hai phía). Đồ thị có chu trình lẻ triệt tiêu mạnh: K4 còn
  24/64, bát diện 1008/4096 = 63/256, Moser 672/2048 = 21/64, W6
  320/1024 = 5/16; riêng C5 gần như không triệt tiêu (30/32).
- **List coloring và paintability khớp AT ở quy mô này**: census gán
  list xấu — C5 k=2: 3/243, C6 k=2: 0/729, K2,4 k=2: 144/46.656,
  K3,3 k=2: 576/46.656; số paint exact (minimax game Lister–Painter)
  bằng AT trên C5, C6, K2,4, K3,3, K4, Moser — kể cả chỗ paint vượt
  chi (K2,4, K3,3: paint = AT = 3 > chi = 2).
- **Đơn điệu theo cạnh trong census**: thêm một cạnh không bao giờ
  làm giảm AT — 0 vi phạm trên mọi census đồ thị con ở trên
  (tổng cộng 94.208 đồ thị con). Chia nhỏ mọi cạnh của K4/K5
  (subdivision, không tam giác) cho AT=3, chi=2, suy biến 2.

## Giới hạn

Chỉ đọc abstract; không tái lập chứng minh `AT <= 4` cho đồ thị phẳng
không tam giác kề, và census đồ thị con của vài đồ thị phẳng mẫu
không phải census mọi đồ thị phẳng. Census list coloring bị giới hạn
palette: gán xấu là chứng chỉ thật của không k-choosable, nhưng 0 gán
xấu chỉ là bằng chứng gợi ý, không phải chứng minh. Game paintability
exact chỉ khả thi ở n nhỏ (Moser k=4 đã tốn ~12 giây).

## English summary

Exact small-scale lab for the Alon–Tarsi number `AT(G)`: graph
polynomial expansion over integer coefficients, orientation identity,
spanning-subgraph censuses of planar samples split by adjacent
triangles (all no-adjacent-triangle subgraphs have `AT <= 3`; `AT = 4`
occurs once in 16,384 subgraphs of W8), all labelled graphs on n<=6
(`AT` is `chi` or `chi+1`, the latter only bipartite), palette-bounded
list-colouring censuses, and exact paintability game solving. Inspired
by the abstract of arXiv:2612.37083; the proof is not reproduced.
Standard library only.
