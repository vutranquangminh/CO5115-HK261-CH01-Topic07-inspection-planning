# **TSP và vòng lặp Bircher: thứ tự bay**

TV3: Thiều Huy Hoàng. Mã nguồn: `tsp/` (nn.py, two_opt.py, held_karp.py, double_tree.py, christofides.py, lkh.py,
tsplib.py), `bircher/` (loop.py, bigben.py), các study `tsp/study.py`, `tsp/routing_study.py`,
`tsp/setcover_study.py`; test ở `tests/test_tsp.py`, `tests/test_tsplib.py`, `tests/test_bircher.py`.

Trạng thái: bản nháp. Mỗi bảng ghi lệnh, config, seed và commit đã chạy. Máy chạy: AMD Ryzen 7 8845H (8 nhân / 16
luồng), RAM 27,8 GiB, Windows 11 (build 26300), Python 3.13.2, NumPy 2.2.6, SciPy 1.18.1, NetworkX 3.7, trimesh 5.2.2,
LKH-3.0.6. Thời gian chỉ để so trong cùng một bảng.

## **Vai trò trong pipeline**

Pha 2 nhận tập S gồm k viewpoint mà set cover (TV2) chọn, và ma trận khoảng cách bay D kích thước k × k do `routing/`
(TV4) tính bằng A* trên lưới voxel rồi lấy bao đóng metric. Đầu ra là thứ tự bay: một hoán vị của 0..k−1, tour khép
kín bắt đầu ở `start`. Giao diện đã chốt:

```python
solve_tour(D, method, start=0, counters=None, **options) -> list[int]
# method: identity | nn | 2opt | lkh | heldkarp | christofides | doubletree
```

`solve_tour` báo lỗi khi gặp method hoặc tuỳ chọn lạ. `counters` nhận số công việc không phụ thuộc ngôn ngữ (số bước
NN, số lần đánh giá và số bước 2-opt, số chuyển trạng thái Held-Karp, số đỉnh lẻ của Christofides).

## **Định nghĩa bài toán**

Cho đồ thị đầy đủ trên k đỉnh với trọng số D(i, j) ≥ 0, D đối xứng. Tìm hoán vị π của {0, ..., k−1} cực tiểu

L(π) = Σ_{i=0}^{k−1} D(π_i, π_{(i+1) mod k}).

D là **metric** khi thỏa thêm bất đẳng thức tam giác D(i, j) ≤ D(i, m) + D(m, j). Khoảng cách bay tránh vật cản là độ
dài đường ngắn nhất trong không gian tự do nên về lý thuyết là metric. Lưới voxel và bước làm mượt đường (string
pulling) có thể làm vỡ tính chất này; `routing/` sửa lại bằng bao đóng metric (Floyd–Warshall). Trước khi giải, các
study của TV3 kiểm tra D đối xứng, hữu hạn và vi phạm tam giác ≤ 10⁻⁹ · max D (`check_D`).

## **Độ khó**

**Metric TSP là NP-khó.** Quy dẫn từ chu trình Hamilton: cho đồ thị G = (V, E), đặt D(u, v) = 1 nếu uv ∈ E và 2 nếu
ngược lại. Trọng số 1 và 2 thỏa bất đẳng thức tam giác (1 + 1 ≥ 2). G có chu trình Hamilton khi và chỉ khi có tour độ
dài đúng |V|. Quy dẫn đa thức nên metric TSP (bản quyết định) là NP-đầy đủ.

**Không có xấp xỉ hằng số cho TSP tổng quát** (không metric) trừ khi P = NP (Sahni và Gonzalez, 1976): đặt trọng số
cạnh không thuộc E bằng α·|V| thì một thuật toán α-xấp xỉ sẽ quyết định được chu trình Hamilton. Vì vậy pha 2 luôn cần
D metric: cận của double-tree và Christofides chỉ đúng trên D metric. Metric TSP cũng là APX-khó (Papadimitriou và
Yannakakis, 1993). Cận 1,5 của Christofides chỉ mới được cải thiện rất nhỏ (Karlin, Klein và Oveis Gharan, 2021).

## **Các thuật toán**

### **Nearest neighbour (NN)**

Từ `start`, luôn đi tới đỉnh chưa thăm gần nhất. O(k²) thời gian, O(k) bộ nhớ. Không có cận hằng số: trên D metric,
tỷ lệ xấu nhất là Θ(log k) (Rosenkrantz, Stearns và Lewis, 1977). Dùng làm tour khởi đầu cho 2-opt.

### **2-opt với neighbour list (2-opt NL10)**

Một bước 2-opt bỏ hai cạnh (a, b), (c, d) và nối (a, c), (b, d), tức đảo đoạn b..c. Đảo đoạn là cách duy nhất để vẫn
còn một chu trình. Vì D đối xứng, đoạn bị đảo giữ nguyên độ dài, nên chỉ cần 4 khoảng cách:

Δ = D(a, c) + D(b, d) − D(a, b) − D(c, d).

Bước được thực hiện khi Δ < −10⁻¹⁰. Lặp lại tới khi không còn bước cải thiện (tối ưu cục bộ) hoặc hết `max_rounds`
(mặc định 10 000).

**Neighbour list.** Nếu Δ < 0 thì D(a, c) < D(a, b) hoặc D(b, d) < D(c, d): một cạnh mới ngắn hơn cạnh bị bỏ ngay bên
cạnh nó. Vì vậy, với mỗi a, chỉ cần thử c theo khoảng cách tăng dần và **dừng khi D(a, c) ≥ D(a, b)**, với cả hai
chiều (b đứng sau hoặc đứng trước a). Điều kiện dừng này chính xác, không bỏ sót bước nào. Nhưng code còn **giới hạn
danh sách ở k = 10 láng giềng gần nhất**. Giới hạn này là heuristic: bước cải thiện có c nằm ngoài 10 láng giềng sẽ bị
bỏ sót, nên kết quả chỉ là tối ưu cục bộ của lân cận bị giới hạn. Trong báo cáo, phương pháp này luôn được gọi là
**2-opt NL10**. `neighbour_k=None` quét đủ mọi cặp và trả về tối ưu cục bộ 2-opt thật
(`test_full_two_opt_is_a_local_optimum` kiểm tra không còn bước Δ < 0).

Mỗi lượt của bản quét đủ tốn O(k²) lần đánh giá; NL10 tốn O(k · 10) lần đánh giá, cộng O(k² log k) một lần để sắp
xếp danh sách láng giềng. Đảo đoạn trên mảng tốn O(k) mỗi bước. Số lượt không bị chặn đa thức trong trường hợp xấu
nhất (Englert, Röglin và Vöcking, 2014). 2-opt không có cận hằng số trên metric TSP.

### **Held-Karp (lời giải tối ưu)**

Quy hoạch động trên tập con: dp[S][j] là độ dài đường ngắn nhất xuất phát từ `start`, đi qua đúng tập S và kết thúc
ở j ∈ S:

dp[S][j] = min_{i ∈ S∖{j}} dp[S∖{j}][i] + D(i, j),  OPT = min_j dp[full][j] + D(j, start).

Thời gian O(k² · 2^k), bộ nhớ O(k · 2^k). Code dùng cho k ≤ 16 (`MAX_N = 16`; `PLAN.md` ghi 15) và làm OPT để tính gap.
Test so Held-Karp với vét cạn trên các instance nhỏ.

### **Double-tree (2-xấp xỉ)**

MST → nhân đôi mọi cạnh → chu trình Euler → bỏ đỉnh lặp (shortcut). Thứ tự DFS preorder của MST chính là chu trình
Euler của cây nhân đôi sau khi bỏ đỉnh lặp, nên code không cần dựng đa đồ thị.

**Chứng minh L ≤ 2·OPT.** Bỏ một cạnh của tour tối ưu được một cây khung, nên MST ≤ OPT. Chu trình Euler dài 2·MST. Bỏ
đỉnh lặp thay một đoạn u → ... → v bằng cạnh uv, không dài thêm nhờ bất đẳng thức tam giác. Vậy L ≤ 2·MST ≤ 2·OPT.

### **Christofides (1,5-xấp xỉ)**

MST → tập O các đỉnh bậc lẻ (|O| chẵn) → ghép cặp hoàn hảo trọng số nhỏ nhất M trên O → chu trình Euler của MST ∪ M →
shortcut. Các bước được ghép bằng tay trong `tsp/christofides.py` (MST của SciPy; NetworkX chỉ cung cấp phép ghép cặp
và chu trình Euler), không gọi hàm Christofides có sẵn của thư viện.

**Chứng minh L ≤ 1,5·OPT.** MST ≤ OPT như trên. Rút tour tối ưu về các đỉnh của O (không dài thêm nhờ tam giác) được
một chu trình chẵn đỉnh; lấy xen kẽ các cạnh được hai cách ghép cặp hoàn hảo, tổng ≤ OPT, nên M ≤ OPT/2. Chu trình
Euler dài MST + M ≤ 1,5·OPT, và shortcut không làm dài thêm. **Bất đẳng thức tam giác được dùng hai lần** (rút tour về
O, và shortcut), đó là lý do D phải qua bao đóng metric.

Độ phức tạp: MST O(k² log k) trên ma trận dày, ghép cặp (blossom) O(|O|³), Euler O(k). Độ dốc thực nghiệm 2,85 (bảng
scaling).

### **LKH-3 (tham chiếu)**

LKH-3 không phải thuật toán do nhóm viết. Nó là bộ giải tham chiếu bên ngoài, dùng để có tour tốt nhất làm mốc khi
k > 16. `tsp/lkh.py` ghi D × 1000 làm tròn thành số nguyên (LKH chỉ nhận số nguyên, giữ độ chính xác mm), chạy
`RUNS = 1`, `SEED = seed + 1` (LKH coi 0 là seed ngẫu nhiên), trong thư mục tạm. Binary: LKH-3.0.6 build từ fork
`c4v4/LKH3` commit `5bd6368`, ba thay đổi chỉ để build trên Windows. Cách build ở `tsp/README.md`, ghi công ở
`tsp/lkh.py`. Gap so với LKH là gap so với một tour tốt, không phải so với OPT đã chứng minh.

## **Vòng lặp Bircher (biến thể lấy mẫu)**

Bircher và cộng sự (2016) gán cho **mỗi tam giác một viewpoint**, rồi lặp: tính chi phí bay giữa các viewpoint → giải
TSP bằng LKH → theo thứ tự tour, chỉnh từng viewpoint để rút ngắn hai chặng nối với nó trong khi vẫn thấy tam giác →
giải lại TSP.

**Khác biệt với bài báo.** Ở bước chỉnh viewpoint, bài báo giải một bài toán tối ưu có ràng buộc (cảm biến, góc tới)
cho từng viewpoint. Code của nhóm (`bircher/loop.py`) **lấy 30 viewpoint hợp lệ** thấy tam giác (cộng viewpoint hiện
tại) và giữ viewpoint có D_euclid(prev, v) + D_euclid(v, next) nhỏ nhất. Đây là **biến thể lấy mẫu**, không phải tái
hiện chính xác. Chi phí cục bộ dùng khoảng cách Euclid cho rẻ, còn tour dùng khoảng cách A*, nên một vòng có thể dài
hơn vòng trước; vòng lặp không dừng vì một vòng dài hơn, chỉ dừng khi mức cải thiện < tol = 0,1 % hoặc hết `n_iter`, và
trả về vòng tốt nhất (`test_stop_rule_ignores_a_longer_round_and_returns_the_best`).

Chi phí mỗi vòng: một ma trận D cỡ |F| × |F| (|F| = số tam giác), tức |F|(|F|−1)/2 cặp A*, cộng một lần LKH và
|F| · 30 phép kiểm tra tầm nhìn.

## **Thực nghiệm**

### **1. Trên fixture: gap, kiểm định, scaling**

Lệnh `python -m tsp.study`, 30 seed (0–29), chạy 28/11 trên code của PR #6 (`10059a5` trên `main`). Lần chạy này LKH
dùng `SEED = 1` cố định (seed thí nghiệm mới được truyền cho LKH từ PR #17). Điểm ngẫu nhiên đều trong khối lập phương
đơn vị (seed sinh instance); TSPLIB eil51 và berlin52 (instance cố định, seed chỉ đổi điểm xuất phát = seed mod n).
Gap = L / OPT − 1, OPT là Held-Karp (n ≤ 15) hoặc OPT công bố của TSPLIB.

| Instance | NN | 2-opt NL10 | Christofides | Double-tree | LKH |
|---|---|---|---|---|---|
| ngẫu nhiên n = 10 | 8,0 % | 0,0 % | 6,3 % | 16,2 % | 0,0 % |
| ngẫu nhiên n = 12 | 8,8 % | 0,1 % | 6,8 % | 17,3 % | 0,0 % |
| ngẫu nhiên n = 15 | 10,9 % | 2,2 % | 8,7 % | 19,3 % | 0,0 % |
| eil51 | 24,3 % | 4,5 % | 12,0 % | 41,9 % | 0,0 % |
| berlin52 | 23,9 % | 5,9 % | 14,1 % | 37,8 % | 0,0 % |

(trung vị gap trên 30 lần)

- **Số lần đạt OPT** (gap < 10⁻⁹) trên 30: LKH 30/30 ở cả năm instance (150/150); 2-opt NL10 18, 15, 9 ở n = 10, 12, 15
  và 0 ở TSPLIB; NN 3, 4, 1.
- **Gap lớn nhất:** Christofides 19,3 % (ngẫu nhiên) và 15,4 % (TSPLIB), dưới cận 50 %; double-tree 37,4 % và 45,1 %,
  dưới cận 100 %.
- **Wilcoxon theo cặp seed, Holm trên 9 phép thử:** 2-opt NL10 tốt hơn Christofides ở cả ba n (p_holm ≤ 2·10⁻⁵); NN
  tốt hơn double-tree (p_holm ≤ 0,014); Christofides tốt hơn NN chỉ có ý nghĩa ở n = 10 (p_holm = 0,028), không có ý
  nghĩa ở n = 12 và 15 (0,26).

**Scaling** (điểm ngẫu nhiên, n = 50 … 1000, 30 seed; Christofides ở n = 1000 chỉ 5 seed):

| n = 1000 | NN | 2-opt NL10 | 2-opt quét đủ | Double-tree | Christofides |
|---|---|---|---|---|---|
| thời gian (trung vị) | 0,019 s | 0,17 s | 3,92 s | 0,17 s | 63,9 s |
| độ dốc log–log thời gian theo n | 1,46 | 1,67 | 2,26 | 1,86 | 2,85 |

Độ dốc dao động khoảng ±0,15 giữa các lần chạy.

**Ablation neighbour list** (cùng file `results/tv3/scaling.csv`, ghép theo seed): tour của NL10 so với 2-opt quét đủ
có trung vị −0,46 %, −0,93 %, −0,65 %, −0,58 %, −0,30 % ở n = 50, 100, 200, 500, 1000, và NL10 ngắn hơn ở 20–25/30 seed.
Như vậy NL10 nhanh hơn khoảng 23 lần ở n = 1000 mà không làm tour dài hơn. Lý do: hai bản dừng ở hai tối ưu cục bộ
khác nhau; NL10 thử các cạnh ngắn trước, còn bản quét đủ thử theo thứ tự chỉ số. Điều này không mâu thuẫn với việc
NL10 có thể bỏ sót bước cải thiện. NN dài hơn 2-opt quét đủ khoảng 10 %.

### **2. Trên khoảng cách bay của khối L (TV4)**

Lệnh `python -m tsp.routing_study`, 30 seed, chạy 28/11 trên routing của PR #2 (LKH `SEED = 1`). Khối chữ L tổng hợp
của TV4, voxel 0,5 m, inflate 0,5 m, A* + làm mượt + bao đóng metric; seed sinh viewpoint ngẫu nhiên. Cùng viewpoint
được giải hai lần: trên D bay và trên D Euclid.

- Mọi D (180) đối xứng, hữu hạn; vi phạm tam giác lớn nhất 7,1·10⁻¹⁵. Đường bay dài hơn đường thẳng khoảng 3,4–4,1 %
  (trung vị D / Euclid theo k).
- Gap trung vị gần như không đổi giữa D bay và D Euclid, ví dụ ở k = 200: NN 18,7 % vs 18,6 %, 2-opt NL10 5,3 % vs
  5,4 %, Christofides 11,1 % vs 11,1 %, double-tree 33,3 % vs 33,2 % (gap so với LKH; k ≤ 15 so với Held-Karp).

Đây là cảnh tổng hợp với viewpoint ngẫu nhiên: nó kiểm tra các bộ giải trên khoảng cách bay thật, không phải kết quả
pipeline.

### **3. Pha 2 trên tập viewpoint của set cover (4 mesh thật)**

Lệnh `python -m tsp.setcover_study`, config `configs/pipeline.yaml` của nhóm (τ = 0,95, mật độ ứng viên 0,2/m², tối
thiểu 150; camera 1–12 m, FOV 90° × 60°, góc tới ≤ 60°; voxel 2 m, inflate 0,4 m, có mặt đất; A* + làm mượt), 30 seed,
tập viewpoint chọn bằng lazy greedy và bằng ILP (TV2). Mọi phương pháp giải trên **cùng một D**. Gap so với Held-Karp
khi k ≤ 16, so với LKH khi lớn hơn.

Chạy 22/12 trên một bản ghép thử: `main` `9d71e75` (đã có #12, #15) cộng PR #18 (`c9e06e1`) và PR #17 (`3a50a30`);
config hash `68a8017f53`, LKH `SEED = seed + 1`. **Chạy lại trên `main` sau khi #18 và #17 được merge** để có số chính
thức. Commit mới hơn của #18 (`64250fb`) cho đúng cùng k và độ dài tour trên seed 0–1 (84/84 dòng).

Gap (%) so với LKH (hoa_hakanaia: so với Held-Karp), trung vị [Q1; Q3], 30 seed:

| Mesh, set cover | k | Độ phủ | Tour LKH (m) | NN | 2-opt NL10 | Christofides | Double-tree |
|---|---|---|---|---|---|---|---|
| BigBen, greedy | 80 | 0,947 | 637,8 | 16,2 [13,7; 18,5] | 5,2 [3,3; 6,5] | 11,5 [10,1; 13,5] | 36,2 [31,7; 40,5] |
| BigBen, ILP | 73 | 0,947 | 623,0 | 20,8 [16,9; 24,7] | 5,2 [3,6; 6,6] | 11,6 [10,0; 13,8] | 36,2 [32,8; 38,6] |
| hoa_hakanaia, greedy | 14 | 0,949 | 117,8 | 9,1 [5,2; 11,5] | 1,0 [0; 4,5] | 7,0 [4,4; 10,3] | 20,1 [14,1; 27,3] |
| hoa_hakanaia, ILP | 13 | 0,947 | 112,8 | 11,1 [6,9; 14,2] | 1,9 [0,2; 4,3] | 4,6 [2,1; 10,0] | 17,1 [10,9; 26,8] |
| mbs_3k, greedy | 150 | 0,895 | 1069 | 19,9 [18,4; 23,4] | 4,8 [3,8; 6,0] | 12,0 [11,1; 13,1] | 37,9 [35,9; 39,4] |
| mbs_3k, ILP | 139 | 0,896 | 1043 | 21,1 [17,8; 23,2] | 4,9 [4,3; 6,1] | 13,1 [11,1; 13,8] | 36,7 [34,5; 40,7] |
| solarPlant, greedy | 39 | 0,946 | 371,0 | 22,2 [16,6; 25,6] | 3,3 [1,5; 4,6] | 12,6 [11,2; 14,2] | 35,2 [29,8; 40,1] |
| solarPlant, ILP | 35,5 | 0,946 | 356,3 | 18,3 [14,4; 24,3] | 3,4 [2,4; 4,7] | 10,9 [8,5; 13,2] | 31,0 [28,2; 37,7] |

Độ phủ là phần diện tích toàn mesh; mbs_3k thấp hơn 0,95 vì một phần mặt không ứng viên nào thấy được.

- D hợp lệ: vi phạm tam giác lớn nhất 2,8·10⁻¹⁴, không viewpoint nào phải dời.
- Trên 60 thể hiện k ≤ 16 (hoa_hakanaia): LKH đạt OPT 60/60; 2-opt NL10 20/60 (gap lớn nhất 11,3 %); Christofides
  lớn nhất 16,7 % (cận 50 %); double-tree lớn nhất 40,8 % (cận 100 %).
- Thứ hạng giữ như trên fixture: LKH < 2-opt NL10 < Christofides < NN < double-tree. Wilcoxon theo cặp seed, Holm trên
  20 phép thử: NN dài hơn 2-opt và 2-opt dài hơn LKH trên cả 4 mesh và cả hai set cover (p_Holm ≤ 3,4·10⁻⁴).
- **ILP cho tour ngắn hơn greedy** (cùng giải bằng LKH) trên cả 4 mesh. Hiệu trung vị greedy − ILP: BigBen 17,4 m
  (p_Holm 2,3·10⁻⁵), hoa_hakanaia 4,9 m (2,3·10⁻⁵), mbs_3k 33,1 m (3,7·10⁻⁸), solarPlant 17,3 m (3,4·10⁻⁴). ILP ngắn
  hơn ở 27, 24, 29 và 25/30 seed.
- Nhưng ở 15/120 cặp, ILP ít viewpoint hơn mà tour lại dài hơn (BigBen 3, hoa_hakanaia 6, mbs_3k 1, solarPlant 5): ít
  điểm dừng không bảo đảm đường bay ngắn hơn. Đó là lý do để chọn viewpoint có tính tới khoảng cách (TV5, Bircher).
- Giải tour mất dưới 0,4 s ở mọi cấu hình (LKH 0,06–0,19 s). Tính D mới tốn: trung vị 53–62 s mỗi thể hiện mbs_3k,
  4,6–6 s với BigBen. Pha 2 không phải nút cổ chai.

Số ở mục này (τ = 0,95, voxel 2 m) và số BigBen ở mục 4 (τ = 1, voxel 1 m conservative) là hai thiết lập khác nhau,
không so chéo.

Kiểm tra chéo với TV4 (2 seed × 4 mesh × 4 pipeline greedy/ILP × 2-opt/LKH): trên bản ghép #15 + #18 (`c9e06e1`) +
#17, `tsp.setcover_study` cho đúng cùng k và độ dài tour với runner `python -m experiments` của TV4 (32/32 cặp, sai
khác 0). Lặp lại với #18 `64250fb`: 30/30 cặp khớp (sai khác ≤ 5·10⁻¹³), và k của greedy và ILP cũng khớp
`setcover.real_study --pipeline-config` của TV2. Hai cặp còn thiếu là mbs_3k seed 0 ILP: runner loại vì ILP chạm giới
hạn 10 s (`budget_seconds`) khi máy bận, trong khi ILP cần khoảng 9,0–9,4 s.

### **4. Bircher trên BigBen so với hai pha**

Lệnh `python -m bircher.bigben`, 30 seed, chạy 21–22/12 trên commit `4fa0389` (`main` = `c292bea` cộng các commit TV3).
BigBen (mesh của bài báo, 526 tam giác, cả 526 tam giác đều phủ được). Lưới voxel 1 m, `conservative=True` (một ô bị
chặn khi tâm ô cách tâm ô đặc ≤ 2,23 m, nên khoảng hở thật ≥ 0,5 m), thêm sàn dày 1,37 m và lấp phần bên trong mesh hở
(`binary_fill_holes`, 5203 ô). Bircher: 8 vòng, 30 mẫu mỗi viewpoint, LKH `SEED = seed + 1`. Hai pha: 1000 ứng viên
(khoảng 720 hợp lệ), greedy với τ = 1, cùng lưới.

| | k | Độ phủ | Gọi D | Thời gian / seed | Tour (m), trung vị [Q1, Q3] |
|---|---|---|---|---|---|
| Bircher (biến thể lấy mẫu) | 526 | 100 % | 8 lần, 526 × 526 | ≈ 89 phút* | 988,4 [981,2; 997,3] |
| Hai pha: greedy + LKH | 113,5 | 99,2 % | 1 lần | ≈ 1 phút | 758,1 [752,0; 771,7] |
| Hai pha: greedy + 2-opt NL10 | | | | | 799,6 |
| Hai pha: greedy + Christofides | | | | | 850,3 |
| Hai pha: greedy + NN | | | | | 908,7 |
| Hai pha: greedy + double-tree | | | | | 1031 |

\* Đo ở seed 19 và 24, khi chỉ 2 tiến trình chạy. 28 seed còn lại chạy song song 15 tiến trình; trung vị 203,5 phút
và có nhiễu do một lần tạm dừng 14 phút. 98 % thời gian Bircher là tính ma trận D.

- Độ dài tour Bircher theo vòng (trung vị): 1738 → 1294 → 1155 → 1090 → 1050 → 1024 → 1005 → 988 m. Vòng cuối vẫn giảm
  1,5 % (> tol 0,1 %), nên vòng lặp **chưa hội tụ** khi dừng ở 8 vòng.
- Bircher dài hơn ở 30/30 seed; Wilcoxon theo cặp seed p = 1,9·10⁻⁹ so với cả LKH và 2-opt NL10, sau Holm (2 phép thử)
  3,7·10⁻⁹.
- Gap pha 2 trên D của hai pha, so với LKH (trung vị): NN 19,7 %, 2-opt NL10 5,0 %, Christofides 11,8 %, double-tree 36,3 %.

**Cách đọc.** Hai phương pháp **không giải cùng một bài toán và không cùng ngân sách**: Bircher phủ 100 % với 526
điểm dừng và tốn thời gian gấp hàng chục lần; hai pha phủ 99,2 % với khoảng 114 điểm dừng. Kết luận được phép: với biến thể
lấy mẫu, 8 vòng và lưới 1 m, Bircher cho tour dài hơn hai pha khoảng 30 % dù tốn nhiều thời gian hơn hẳn. Đây là một
đánh đổi (độ phủ 100 % và một viewpoint cho mỗi tam giác, đổi lấy tour dài hơn và chi phí tính D lớn), không phải kết
luận về phương pháp gốc của bài báo. Không so được với số Big Ben của bài báo vì nhóm không truy cập được bản đầy đủ.

## **Tóm tắt các đảm bảo**

| Phương pháp | Đảm bảo | Thời gian | Bộ nhớ |
|---|---|---|---|
| NN | không có hằng số; Θ(log k) xấu nhất trên metric | O(k²) | O(k) |
| 2-opt NL10 | tối ưu cục bộ của lân cận giới hạn | O(10·k) / lượt, + O(k² log k) | O(k²) khi sắp xếp |
| 2-opt quét đủ | tối ưu cục bộ 2-opt | O(k²) / lượt | O(k) |
| Held-Karp | tối ưu | O(k² 2^k) | O(k 2^k) |
| Double-tree | ≤ 2·OPT (D metric) | O(k² log k) | O(k²) |
| Christofides | ≤ 1,5·OPT (D metric) | O(k³) | O(k²) |
| LKH-3 | không có cận; tham chiếu | — | — |

## **Hạn chế**

- Bircher là biến thể lấy mẫu, chưa hội tụ ở 8 vòng, và chưa so được với số của bài báo.
- BigBen không kín (đáy hở, 12 cạnh biên ở z −54,22 … −51,55). Lượt BigBen chạy trước khi PR #12 và #15 vá phần
  routing và geometry, nên script tự thêm sàn và lấp phần bên trong, và tự kiểm tra lại mọi mẫu (trên mặt đất, ô trống,
  thấy tam giác). Từ PR #15, sampler chỉ trả mẫu đã kiểm tra; phần tự kiểm tra được giữ làm lớp phòng hờ.
- Số liệu fixture và khối L ngày 28/11 dùng LKH `SEED = 1`. LKH vẫn đạt OPT 150/150 trên fixture, nên điều này không đổi
  kết luận về gap.
- Gap so với LKH khi k > 16 là gap so với một tour tốt, không phải OPT đã chứng minh.

## **Gợi ý cho phần video (4 đến 4,5 phút)**

1. Bài toán và vì sao NP-khó (quy dẫn chu trình Hamilton, 30 giây).
2. 2-opt: Δ bằng 4 khoảng cách; neighbour list: điều kiện dừng chính xác, giới hạn k = 10 là heuristic (1 phút).
3. Chứng minh Christofides ≤ 1,5·OPT và chỗ dùng bất đẳng thức tam giác (1 phút).
4. Kết quả: bảng gap, độ dốc log–log, pha 2 trên mesh thật (1 phút).
5. Bircher: bài báo làm gì, code làm gì, kết quả BigBen và cách đọc (1 phút).

## **Tài liệu tham khảo của phần này**

* Christofides, N. (1976). Worst-case analysis of a new heuristic for the travelling salesman problem. Report 388,
  GSIA, Carnegie Mellon University.
* Held, M., Karp, R. M. (1962). A dynamic programming approach to sequencing problems. Journal of SIAM, 10(1).
* Rosenkrantz, D. J., Stearns, R. E., Lewis, P. M. (1977). An analysis of several heuristics for the traveling
  salesman problem. SIAM Journal on Computing, 6(3).
* Sahni, S., Gonzalez, T. (1976). P-complete approximation problems. Journal of the ACM, 23(3).
* Papadimitriou, C. H., Yannakakis, M. (1993). The traveling salesman problem with distances one and two. Mathematics
  of Operations Research, 18(1).
* Englert, M., Röglin, H., Vöcking, B. (2014). Worst case and probabilistic analysis of the 2-Opt algorithm for the
  TSP. Algorithmica, 68(1).
* Karlin, A. R., Klein, N., Oveis Gharan, S. (2021). A (slightly) improved approximation algorithm for metric TSP.
  STOC 2021.
* Helsgaun, K. (2017). An extension of the Lin-Kernighan-Helsgaun TSP solver for constrained traveling salesman and
  vehicle routing problems. Roskilde University (LKH-3).
* Reinelt, G. (1991). TSPLIB: a traveling salesman problem library. ORSA Journal on Computing, 3(4).
* Bircher, A. et al. (2016). Three-dimensional coverage path planning via viewpoint resampling and tour optimization
  for aerial robots. Autonomous Robots, 40(6).
