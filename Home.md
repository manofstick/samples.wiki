points

```
#include "../../point_search.h"
#include <iterator>
#include <vector>
#include <algorithm>
#include <tuple>
#include <memory>

typedef std::vector<int8_t>  Ids;
typedef std::vector<int32_t> Ranks;
typedef std::vector<float>   Floats;
typedef std::vector<Point>   Points;

typedef std::unique_ptr<Ids>    IdsPtr;
typedef std::unique_ptr<Ranks>  RanksPtr;
typedef std::unique_ptr<Floats> FloatsPtr;
typedef std::unique_ptr<Points> PointsPtr;

typedef std::tuple<IdsPtr, RanksPtr, FloatsPtr, FloatsPtr> FlattenedPoints;

struct SearchContext
{
	SearchContext(const Point* points_begin, const Point* points_end);
	int32_t search(const Rect& rect, const int32_t count, Point* out_points);

	bool good;

	std::tuple<float, float, FlattenedPoints>  a;
	std::tuple<float, float, FlattenedPoints> b1;
	std::tuple<float, float, FlattenedPoints> b2;
	std::tuple<float, float, FlattenedPoints> c1;
	std::tuple<float, float, FlattenedPoints> c2;
	std::tuple<float, float, FlattenedPoints> c3;
	std::tuple<float, float, FlattenedPoints> c4;
	std::tuple<float, float, FlattenedPoints> d1;
	std::tuple<float, float, FlattenedPoints> d2;
	std::tuple<float, float, FlattenedPoints> d3;
	std::tuple<float, float, FlattenedPoints> d4;
	std::tuple<float, float, FlattenedPoints> d5;
	std::tuple<float, float, FlattenedPoints> d6;
	std::tuple<float, float, FlattenedPoints> d7;
	std::tuple<float, float, FlattenedPoints> d8;
};

std::tuple<float, float, FlattenedPoints> create_flattened(const Point* points_begin, const Point* points_end)
{
	auto rankedAll = PointsPtr(new Points(points_begin, points_end));
	sort(begin(*rankedAll), end(*rankedAll), [](const Point& a, const Point& b){ return a.rank < b.rank; });

	auto size = rankedAll->size();

	auto ids   = IdsPtr   (new Ids   (size));
	auto ranks = RanksPtr (new Ranks (size));
	auto xs    = FloatsPtr(new Floats(size));
	auto ys    = FloatsPtr(new Floats(size));

	for (auto i = 0; i < size; ++i)
	{
		(*ids)  [i] = (*rankedAll)[i].id;
		(*ranks)[i] = (*rankedAll)[i].rank;
		(*xs)   [i] = (*rankedAll)[i].x;
		(*ys)   [i] = (*rankedAll)[i].y;
	}

	return std::tuple<float, float, FlattenedPoints>(points_begin->x, (points_end-1)->x, FlattenedPoints(IdsPtr(ids.release()), RanksPtr(ranks.release()), FloatsPtr(xs.release()), FloatsPtr(ys.release())));
}

SearchContext::SearchContext(const Point* points_begin, const Point* points_end)
{
	if (points_begin == points_end)
	{
		good = false;
		return;
	}
	good = true;

	auto x_sorted = PointsPtr(new Points(points_begin, points_end));
	sort(begin(*x_sorted), end(*x_sorted), [](const Point& a, const Point& b){ return a.x < b.x; });

	auto point_count = x_sorted->size();

	auto one_eighth_count   = point_count / 8 * 1;
	auto two_eights_count   = point_count / 8 * 2;
	auto three_eighth_count = point_count / 8 * 3;
	auto four_eights_count  = point_count / 8 * 4;
	auto five_eighth_count  = point_count / 8 * 5;
	auto six_eights_count   = point_count / 8 * 6;
	auto seven_eighth_count = point_count / 8 * 7;

	auto zero_eighth  = &(*(x_sorted.get()))[0];
	auto one_eighth   = zero_eighth + one_eighth_count;
	auto two_eights   = zero_eighth + two_eights_count;
	auto three_eighth = zero_eighth + three_eighth_count;
	auto four_eights  = zero_eighth + four_eights_count;
	auto five_eighth  = zero_eighth + five_eighth_count;
	auto six_eights   = zero_eighth + six_eights_count;
	auto seven_eighth = zero_eighth + seven_eighth_count;
	auto eight_eighth = zero_eighth + point_count;

	a = create_flattened(zero_eighth, eight_eighth);

	b1 = create_flattened(zero_eighth, four_eights);
	b2 = create_flattened(four_eights, eight_eighth);

	c1 = create_flattened(zero_eighth, two_eights);
	c2 = create_flattened(two_eights,  four_eights);
	c3 = create_flattened(four_eights, six_eights);
	c4 = create_flattened(six_eights,  eight_eighth);

	d1 = create_flattened(zero_eighth,  one_eighth);
	d2 = create_flattened(one_eighth,   two_eights);
	d3 = create_flattened(two_eights,   three_eighth);
	d4 = create_flattened(three_eighth, four_eights);
	d5 = create_flattened(four_eights,  five_eighth);
	d6 = create_flattened(five_eighth,  six_eights);
	d7 = create_flattened(six_eights,   seven_eighth);
	d8 = create_flattened(seven_eighth, eight_eighth);
}

void create_point(Point* pt, int8_t* ids, int32_t* ranks, float* xs, float* ys, Points::size_type idx)
{
	pt->id   = ids[idx];
	pt->rank = ranks[idx];
	pt->x    = xs[idx];
	pt->y    = ys[idx];
}

int32_t searchy(const Rect& r, const int32_t count, Point* out_points, const FlattenedPoints& points)
{
	using namespace std;

	auto& ids_   = get<0>(points);
	auto& ranks_ = get<1>(points);
	auto& xs_    = get<2>(points);
	auto& ys_    = get<3>(points);

	auto pointsCounts = (*ids_).size();
	if (pointsCounts == 0)
		return 0;

	int8_t*  ids   = &(*(ids_  .get()))[0];
	int32_t* ranks = &(*(ranks_.get()))[0];
	float*   xs    = &(*(xs_   .get()))[0];
	float*   ys    = &(*(ys_   .get()))[0];

	int32_t result_count = 0;

	register auto rect = r;
	for (Points::size_type i = 0; i < pointsCounts; ++i)
	{
		if (rect.ly <= ys[i] && rect.hy >= ys[i] && rect.lx <= xs[i] && rect.hx >= xs[i])
		{
			create_point(out_points++, ids, ranks, xs, ys, i);
			if (++result_count == count)
				break;
		}
	}
	return result_count;
}

int32_t SearchContext::search(const Rect& rect, const int32_t count, Point* out_points)
{
	using namespace std;

	if (!good)
		return 0;

	if (rect.hx < get<1>(b1))
	{
		if (rect.hx <= get<1>(c1))
		{
			if (rect.hx <= get<1>(d1))
				return searchy(rect, count, out_points, get<2>(d1));
			if (rect.lx > get<1>(d1))
				return searchy(rect, count, out_points, get<2>(d2));
			return searchy(rect, count, out_points, get<2>(c1));
		}
		if (rect.lx > get<1>(c1))
		{
			if (rect.hx <= get<1>(d3))
				return searchy(rect, count, out_points, get<2>(d3));
			if (rect.lx > get<1>(d3))
				return searchy(rect, count, out_points, get<2>(d4));
			return searchy(rect, count, out_points, get<2>(c2));
		}
		return searchy(rect, count, out_points, get<2>(b1));
	}
	if (rect.lx > get<1>(b1))
	{
		if (rect.hx <= get<1>(c3))
		{
			if (rect.hx <= get<1>(d5))
				return searchy(rect, count, out_points, get<2>(d5));
			if (rect.lx > get<1>(d5))
				return searchy(rect, count, out_points, get<2>(d6));
			return searchy(rect, count, out_points, get<2>(c3));
		}
		if (rect.lx > get<1>(c3))
		{
			if (rect.hx <= get<1>(d7))
				return searchy(rect, count, out_points, get<2>(d7));
			if (rect.lx > get<1>(d7))
				return searchy(rect, count, out_points, get<2>(d8));
			return searchy(rect, count, out_points, get<2>(c4));
		}
		return searchy(rect, count, out_points, get<2>(b2));
	}

	return searchy(rect, count, out_points, get<2>(a));
}

extern "C" __declspec(dllexport)
SearchContext* __stdcall
create(const Point* points_begin, const Point* points_end)
{
	return new SearchContext(points_begin, points_end);
}

extern "C" __declspec(dllexport)
int32_t __stdcall
search(SearchContext* sc, const Rect rect, const int32_t count, Point* out_points)
{
	return sc->search(rect, count, out_points);
}

extern "C" __declspec(dllexport)
SearchContext* __stdcall
destroy(SearchContext* sc)
{
	delete sc;
	return nullptr;
}
```



points 2
```
#include "../../point_search.h"
#include <iterator>
#include <vector>
#include <algorithm>
#include <tuple>
#include <memory>
#include <unordered_set>
#include "ppl.h"

using namespace std;
using concurrency::parallel_sort;

struct Coordinate {
	Coordinate() {}
	Coordinate(float x, float y) { this->x = x; this->y = y; }
	float x;
	float y;
};

typedef std::vector<Coordinate> Coordinates;
typedef std::vector<int8_t>		Ids;
typedef std::vector<int32_t>	Ranks;

typedef std::vector<Point>   Points;
typedef std::unique_ptr<Points> PointsPtr;

auto sortByRank = [](const Point& a, const Point& b) { return a.rank < b.rank; };
auto sortByX    = [](const Point& a, const Point& b) { return a.x    < b.x;    };
auto sortByY    = [](const Point& a, const Point& b) { return a.y    < b.y;    };

struct OrderedPoints {
private:
	Points _by_rank;
	Points _by_x;
	Points _by_y;

public:
	OrderedPoints(Points& points, bool sortedByRank)
	{
		_by_rank.swap(points);
		_by_x = _by_rank;
		_by_y = _by_rank;

		if (!sortedByRank)
			parallel_sort(_by_rank.begin(), _by_rank.end(), sortByRank);
		parallel_sort(_by_x.begin(), _by_x.end(), sortByX);
		parallel_sort(_by_y.begin(), _by_y.end(), sortByY);
	}

	const Points& ByRank() 	{ return _by_rank; }
	const Points& ByX()		{ return _by_x; }
	const Points& ByY()		{ return _by_y;	}
};

typedef std::list<std::function<void()>> VoidFunctions;

typedef std::shared_ptr<OrderedPoints> OrderedPointsSPtr;

struct Surface;
typedef unique_ptr<Surface> SurfacePtr;

struct Surface
{
	Surface(OrderedPointsSPtr lazyPoints, bool isVertical, VoidFunctions& creators)
	{
		const auto& byRank = lazyPoints->ByRank();

		auto pointCount = byRank.size();
		if (pointCount == 0)
			return;

		_rankings = Ranks(byRank.size());
		for (int i = 0; i < _rankings.size(); ++i)
		{
			_rankings[i] = byRank[i].rank;
		}

		_area = Rect();
		_area.lx = lazyPoints->ByX().front().x;
		_area.hx = lazyPoints->ByX().back().x;
		_area.ly = lazyPoints->ByY().front().y;
		_area.hy = lazyPoints->ByY().back().y;

		auto midPoint = pointCount / 2;
		if (midPoint < 1000) // TODO: Make a constant or remove or something
			return;

		if (!isVertical)
		{
			auto addLeft = [&, lazyPoints, midPoint](){
				auto count = midPoint;
				auto points = Points(count);
				auto byX = lazyPoints->ByX();
				for (auto i = 0; i < count; ++i)
					points[i] = byX[i];

				_left = SurfacePtr(new Surface(OrderedPointsSPtr(new OrderedPoints(points, false)), false, creators));
			};
			creators.push_back(addLeft);

			auto addRight = [&, lazyPoints, pointCount, midPoint](){
				auto count = pointCount - midPoint;
				auto points = Points(count);
				auto byX = lazyPoints->ByX();
				for (auto i = 0; i < count; ++i)
					points[i] = byX[midPoint+i];

				_right = SurfacePtr(new Surface(OrderedPointsSPtr(new OrderedPoints(points, false)), false, creators));
			};
			creators.push_back(addRight);
		}

		auto addBottom = [&, lazyPoints, midPoint](){
			auto count = midPoint;
			auto points = Points(count);
			auto byY = lazyPoints->ByY();
			for (auto i = 0; i < count; ++i)
				points[i] = byY[i];

			_bottom = SurfacePtr(new Surface(OrderedPointsSPtr(new OrderedPoints(points, false)), true, creators));
		};
		creators.push_back(addBottom);

		auto addTop = [&, lazyPoints, pointCount, midPoint](){
			auto count = pointCount - midPoint;
			auto points = Points(count);
			auto byY = lazyPoints->ByY();
			for (auto i = 0; i < count; ++i)
				points[i] = byY[midPoint + i];

			_top = SurfacePtr(new Surface(OrderedPointsSPtr(new OrderedPoints(points, false)), true, creators));
		};
		creators.push_back(addTop);
	}

	SurfacePtr _left;
	SurfacePtr _right;
	SurfacePtr _top;
	SurfacePtr _bottom;

	Rect _area;
	Ranks _rankings;
};

struct SearchContext
{
	int32_t _points_count;
	Coordinates _coordinates;
	Ids _ids;

	SurfacePtr _topLevel;

	void make(SurfacePtr& surface, Points& points, bool isVertical, VoidFunctions& creators)
	{
		parallel_sort(begin(points), end(points), sortByRank);
	}

	SearchContext(const Point* points_begin, const Point* points_end)
		: _points_count(0)
	{
		auto rankedAll = Points(points_begin, points_end);
		parallel_sort(begin(rankedAll), end(rankedAll), sortByRank);

		auto points_count = rankedAll.size();
		if (points_count > std::numeric_limits<int32_t>::max())
			return;

		_points_count = (int)points_count;
		auto coordinates = Coordinates(_points_count);
		auto ids = Ids(_points_count);
		for (Points::size_type i = 0; i < _points_count; ++i)
		{
			auto& pt = rankedAll[i];
			if (pt.rank != i) // !! NB. We rely on the rank being just an index !! Another rank table could be put in at the cost of memory.
				return;
			coordinates[i] = Coordinate(pt.x, pt.y);
			ids[i] = pt.id;
		}
		_coordinates.swap(coordinates);
		_ids.swap(ids);

		auto topLevelPoints = OrderedPointsSPtr(new OrderedPoints(rankedAll, true));
		auto creators = VoidFunctions();

		_topLevel = SurfacePtr(new Surface(topLevelPoints, false, creators));

		for (auto i = 0; !creators.empty() && i < 60/*based on memory*/; ++i)
		{
			auto add_a_surface = creators.front();
			creators.pop_front();
			add_a_surface();
		}
	}

	void create_point(Point* pt, int rank)
	{
		pt->id   = _ids[rank];
		pt->rank = rank;
		pt->x    = _coordinates[rank].x;
		pt->y    = _coordinates[rank].y;
	}

	int32_t search(const SurfacePtr& surface, const Rect& rect, const int32_t count, Point* out_points)
	{
		if (surface->_left   && rect.hx < surface->_left  -> _area.hx) return search(surface->_left,   rect, count, out_points);
		if (surface->_right  && rect.lx > surface->_right -> _area.lx) return search(surface->_right,  rect, count, out_points);
		if (surface->_bottom && rect.hy < surface->_bottom-> _area.hy) return search(surface->_bottom, rect, count, out_points);
		if (surface->_top    && rect.ly > surface->_top   -> _area.ly) return search(surface->_top,    rect, count, out_points);

		using namespace std;
		int32_t result_count = 0;
		for (auto r : surface->_rankings) {
			auto const & pt = _coordinates[r];
			if (rect.ly <= pt.y && rect.hy >= pt.y && rect.lx <= pt.x && rect.hx >= pt.x)
			{
				create_point(out_points++, r);
				if (++result_count == count)
					break;
			}
		}
		return result_count;
	}

	int32_t search(const Rect& rect, const int32_t count, Point* out_points)
	{
		return search(_topLevel, rect, count, out_points);
	}
};

extern "C" __declspec(dllexport)
SearchContext* __stdcall
create(const Point* points_begin, const Point* points_end)
{
	return new SearchContext(points_begin, points_end);
}

extern "C" __declspec(dllexport)
int32_t __stdcall
search(SearchContext* sc, const Rect rect, const int32_t count, Point* out_points)
{
	return sc->search(rect, count, out_points);
}

extern "C" __declspec(dllexport)
SearchContext* __stdcall
destroy(SearchContext* sc)
{

	delete sc;
	return nullptr;
}
```


next
```
#include "../../point_search.h"

#include <vector>
#include <functional>
#include "ppl.h"

using namespace std;
using concurrency::parallel_sort;

typedef vector<const Point*> Points;

struct Surface;
typedef shared_ptr<Surface> SurfacePtr;
SurfacePtr surface_factory(Points& points, int depth);

struct PointIterator;

struct PointIterator
{
	virtual const Point* iterate() = 0;
};

struct NullIterator
	: PointIterator
{
	const Point* iterate() { return nullptr; }
};

struct AllIterator
	: PointIterator
{
	const Points& points;
	Points::const_iterator it;

	AllIterator(const Points& points)
		: points(points)
	{}

	void reset()
	{
		this->it = points.begin();
	}

	const Point* iterate()
	{
		if (it == points.end())
			return nullptr;
		auto result = *it;
		++it;
		return result;
	}
};

struct SimpleIterator
	: PointIterator
{
	const Points& points;

	Rect rect;
	Points::const_iterator it;

	SimpleIterator(const Points& points)
		: points(points)
	{}

	void reset(const Rect& rect)
	{
		this->rect = rect;
		this->it = points.begin();
		while (it != points.end() && ((*it)->x < rect.lx || (*it)->x > rect.hx || (*it)->y < rect.ly || (*it)->y > rect.hy))
			++it;
	}

	const Point* iterate()
	{
		if (it == points.end())
			return nullptr;

		auto result = *it;
		do {
			++it;
		} while (it != points.end() && ((*it)->x < rect.lx || (*it)->x > rect.hx || (*it)->y < rect.ly || (*it)->y > rect.hy));
		return result;
	}
};

struct ComplexIterator
	: PointIterator
{
	PointIterator* a;
	PointIterator* b;

	const Point* aValue;
	const Point* bValue;

	ComplexIterator()
	{

	}

	void reset(PointIterator* a, PointIterator* b)
	{
		this->a = a;
		this->b = b;

		aValue = a->iterate();
		bValue = b->iterate();
	}

	const Point* iterate()
	{
		if (aValue && (!bValue || aValue->rank < bValue->rank))
		{
			auto result = aValue;
			aValue = a->iterate();
			return result;
		}
		if (bValue)
		{
			auto result = bValue;
			bValue = b->iterate();
			return result;
		}
		return nullptr;
	}
};

struct Surface
{
	const int depth;
	Rect area;

	Surface(int depth)
		: depth(depth)
	{}

	virtual PointIterator* get_iterator(const Rect& rect) = 0;

	void sort(Points& points, function<bool(const Point*, const Point*)> f)
	{
		parallel_sort(points.begin(), points.end(), f);
	}
};


struct SimpleSurface
	: Surface
{
	Points points;

	NullIterator null_iterator;
	AllIterator all_points_iterator;
	SimpleIterator simple_iterator;

	SimpleSurface(Points& points, int depth)
		: Surface(depth)
		, all_points_iterator(this->points)
		, simple_iterator(this->points)
	{
		sort(points, [](const Point* a, const Point* b){ return a->rank < b->rank; });

		area.lx = numeric_limits<float>::max();
		area.hx = -numeric_limits<float>::max();
		area.ly = numeric_limits<float>::max();
		area.hy = -numeric_limits<float>::max();
		for (auto const pt : points)
		{
			area.lx = min(area.lx, pt->x);
			area.hx = max(area.hx, pt->x);
			area.ly = min(area.ly, pt->y);
			area.hy = max(area.hy, pt->y);
		}

		this->points.swap(points);
	}

	PointIterator* get_iterator(const Rect& rect)
	{
		if (rect.lx > area.hx || rect.hx < area.lx || rect.ly > area.hy || rect.hy < area.ly)
			return &(null_iterator);

		if (rect.lx <= area.lx && rect.hx >= area.hx && rect.ly <= area.ly && rect.hy >= area.hy)
		{
			all_points_iterator.reset();
			return &(all_points_iterator);
		}

		simple_iterator.reset(rect);
		return &(simple_iterator);
	}
};

struct ComplexSurface
	: Surface
{
	ComplexSurface(int depth)
		: Surface(depth)
	{}

	void split(Points& points, int midPoint, SurfacePtr& lower, SurfacePtr& upper)
	{
		if (midPoint == 0)
		{
			lower = SurfacePtr(new SimpleSurface(points, depth + 1));
			upper = SurfacePtr(new SimpleSurface(Points(), depth + 1));
			return;
		}

		auto upper_points = Points(points.size() - midPoint);
		copy(points.begin() + midPoint, points.end(), upper_points.begin());

		auto lower_points = Points();
		points.resize(midPoint);
		points.shrink_to_fit();
		points.swap(lower_points);

		lower = surface_factory(lower_points, depth + 1);
		upper = surface_factory(upper_points, depth + 1);
	}
};

struct ComplexSurfaceX
	: ComplexSurface
{
	SurfacePtr lhs;
	SurfacePtr rhs;

	NullIterator null_iterator;
	ComplexIterator complex_iterator;
	
	ComplexSurfaceX(Points& points, int depth)
		: ComplexSurface(depth)
	{
		sort(points, [](const Point* a, const Point* b){ return a->x < b->x; });

		area.lx = points.front()->x;
		area.hx = points.back()->x;

		area.ly = numeric_limits<float>::max();
		area.hy = -numeric_limits<float>::max();
		for (auto const pt : points)
		{
			area.ly = min(area.ly, pt->y);
			area.hy = max(area.hy, pt->y);
		}

		auto midPoint = (int)points.size() / 2;
		while (midPoint > 0 && points[midPoint]->x == points[midPoint + 1]->x)
			midPoint--;

		split(points, midPoint, lhs, rhs);
	}

	PointIterator* get_iterator(const Rect& rect)
	{
		if (rect.lx > area.hx || rect.hx < area.lx || rect.ly > area.hy || rect.hy < area.ly)
			return &(null_iterator);

		if (rect.lx > lhs->area.hx)
			return rhs->get_iterator(rect);

		if (rect.hx < rhs->area.lx)
			return lhs->get_iterator(rect);

		complex_iterator.reset(lhs->get_iterator(rect), rhs->get_iterator(rect));
		return &(complex_iterator);
	}
};

struct ComplexSurfaceY
	: ComplexSurface
{
	SurfacePtr bottom;
	SurfacePtr top;

	NullIterator null_iterator;
	ComplexIterator complex_iterator;

	ComplexSurfaceY(Points& points, int depth)
		: ComplexSurface(depth)
	{
		sort(points, [](const Point* a, const Point* b){ return a->y < b->y; });

		area.ly = points.front()->y;
		area.hy = points.back()->y;

		area.lx = numeric_limits<float>::max();
		area.hx = -numeric_limits<float>::max();
		for (auto const pt : points)
		{
			area.lx = min(area.lx, pt->x);
			area.hx = max(area.hx, pt->x);
		}

		auto midPoint = (int)points.size() / 2;
		while (midPoint > 0 && points[midPoint]->y == points[midPoint + 1]->y)
			midPoint--;

		split(points, midPoint, bottom, top);
	}

	PointIterator* get_iterator(const Rect& rect)
	{
		if (rect.lx > area.hx || rect.hx < area.lx || rect.ly > area.hy || rect.hy < area.ly)
			return &(null_iterator);

		if (rect.ly > bottom->area.hy)
			return top->get_iterator(rect);

		if (rect.hy < top->area.ly)
			return bottom->get_iterator(rect);

		complex_iterator.reset(bottom->get_iterator(rect), top->get_iterator(rect));
		return &(complex_iterator);
	}
};


SurfacePtr surface_factory(Points& points, int depth)
{
	if (points.size() < 15000)
		return SurfacePtr(new SimpleSurface(points, depth));

	if (depth % 2 == 0)
		return SurfacePtr(new ComplexSurfaceX(points, depth));

	return SurfacePtr(new ComplexSurfaceY(points, depth));
}

struct SearchContext
{
	vector<Point> point_storage;
	SurfacePtr top;

	SearchContext(const Point* points_begin, const Point* points_end)
	{
		auto points_count = points_end - points_begin;
		point_storage.resize(points_count);
		for (auto p = points_begin; p != points_end; ++p)
			point_storage[p->rank] = *p;

		Points points(point_storage.size());
		int idx = 0;
		for (const auto& pt : point_storage)
			points[idx++] = &pt;

		top = surface_factory(points, 0);
	}

	int32_t search(const Rect& rect, const int32_t count, Point* out_points)
	{
		auto found_count = 0;
		auto iterator = top->get_iterator(rect);

		for (auto p = iterator->iterate(); p; p = iterator->iterate())
		{
			*out_points = *p;
			++out_points;
			if (++found_count == count)
				break;
		}
		return found_count;
	}
};

extern "C" __declspec(dllexport) SearchContext* __stdcall create(const Point* points_begin, const Point* points_end)
{
	return new SearchContext(points_begin, points_end);
}

extern "C" __declspec(dllexport) int32_t __stdcall search(SearchContext* sc, const Rect rect, const int32_t count, Point* out_points)
{
	return sc->search(rect, count, out_points);
}

extern "C" __declspec(dllexport) SearchContext* __stdcall destroy(SearchContext* sc)
{
	delete sc;
	return nullptr;
}
```

pretty good

```
#include "../../point_search.h"

#include <vector>
#include <functional>
#include <chrono>
#include "ppl.h"
#include "ppltasks.h"

#include "bitset.h"

using namespace std;

struct Coordinate {
	Coordinate() : x(0), y(0) {}
	Coordinate(float x, float y) : x(x), y(y) { }
	float x;
	float y;
};

const int MinimumSizeToUseMappingSort = 10000;

typedef std::vector<Coordinate> Coordinates;
typedef std::vector<int8_t>		Ids;
typedef std::vector<int32_t>	Ranks;

struct Mappings
{
	Mappings(const Mappings& that) = delete;

	Mappings(int point_count, const Coordinates& coordinates, const Ids& ids)
		: points_count(point_count)
		, coordinates(coordinates)
		, ids(ids)
		, x_sorted_rank_idxes(point_count)
		, y_sorted_rank_idxes(point_count)
		, rank_idx_to_x_sorted_idxes(point_count)
		, rank_idx_to_y_sorted_idxes(point_count)
	{}

	int points_count;
	const Coordinates& coordinates;
	const Ids& ids;
	vector<int32_t> x_sorted_rank_idxes;
	vector<int32_t> y_sorted_rank_idxes;
	vector<int32_t> rank_idx_to_x_sorted_idxes;
	vector<int32_t> rank_idx_to_y_sorted_idxes;
};

inline bool PointInRect(const Rect& rect, const Coordinate& pt)
{
	return (pt.y >= rect.ly && pt.y <= rect.hy && pt.x >= rect.lx && pt.x <= rect.hx);
}

static void SortByRank(int total_points_count, Ranks& rankCollection)
{
	BitSet ws(total_points_count);
	for (auto it : rankCollection)
		ws.set(it);

	int idx = 0;
	for (auto it = ws.get_values_iterator(); !it.at_end(); ++it)
		rankCollection[idx++] = *it;
}

static void SortByCoordinate(int point_count, Ranks& rankCollection, const vector<int32_t>& rank_idx_to_coord_sorted_idxes, const vector<int32_t>& coord_sorted_rank_idxes)
{
	BitSet ws(point_count);
	for (auto it : rankCollection)
		ws.set(rank_idx_to_coord_sorted_idxes[it]);

	int idx = 0;
	for (auto it = ws.get_values_iterator(); !it.at_end(); ++it)
		rankCollection[idx++] = coord_sorted_rank_idxes[*it];
}

struct Surface;
typedef shared_ptr<Surface> SurfacePtr;
SurfacePtr surface_factory(const Mappings&, Ranks&, int depth);

struct PointIterator;

struct PointIterator
{
	virtual int32_t iterate() = 0;
};

struct NullIterator
	: PointIterator
{
	int32_t iterate() { return -1; }
};

NullIterator null_iterator;

struct AllIterator
	: PointIterator
{
	const Ranks& points;

	Ranks::const_iterator it;

	AllIterator(const Ranks& points)
		: points(points)
	{}

	void reset()
	{
		this->it = points.begin();
	}

	int32_t iterate()
	{
		if (it == points.end())
			return -1;
		auto result = *it;
		++it;
		return result;
	}
};

struct SimpleIterator
	: PointIterator
{
	const Coordinates& coordinates;
	const Ranks& points;
	const int points_count;

	Rect rect;
	Ranks::const_iterator it;

	SimpleIterator(const Coordinates& coordinates, const Ranks& points)
		: points(points)
		, points_count((int)points.size())
		, coordinates(coordinates)
	{}

	/*
	void reset(const Rect& rect)
	{
		this->rect = rect;
		this->it = points.begin();
		while (it != points.end() && !PointInRect(rect, coordinates[*it])) { ++it; }
	}
	*/
	//void reset(const Rect& r)
	//{
	//	this->rect = r;

	//	const Rect rect = r;

	//	auto i = 0;
	//	auto count = points.size();

	//	auto rect_ly = _mm_set_ps(rect.ly, rect.ly, rect.ly, rect.ly);
	//	auto rect_hy = _mm_set_ps(rect.hy, rect.hy, rect.hy, rect.hy);
	//	auto rect_lx = _mm_set_ps(rect.lx, rect.lx, rect.lx, rect.lx);
	//	auto rect_hx = _mm_set_ps(rect.hx, rect.hx, rect.hx, rect.hx);

	//	for (; i < count - 4; i += 4)
	//	{
	//		auto& pt0 = coordinates[points[i + 0]];
	//		auto& pt1 = coordinates[points[i + 1]];
	//		auto& pt2 = coordinates[points[i + 2]];
	//		auto& pt3 = coordinates[points[i + 3]];

	//		auto pt_x = _mm_set_ps(pt0.x, pt1.x, pt2.x, pt3.x);
	//		auto pt_y = _mm_set_ps(pt0.y, pt1.y, pt2.y, pt3.y);

	//		auto rect_ly_check = _mm_cmpge_ps(pt_y, rect_ly);
	//		auto signs = _mm_movemask_ps(rect_ly_check);
	//		if (signs == 0)
	//			continue;

	//		auto rect_hy_check = _mm_cmple_ps(pt_y, rect_hy);
	//		signs &= _mm_movemask_ps(rect_hy_check);
	//		if (signs == 0)
	//			continue;

	//		auto rect_lx_check = _mm_cmpge_ps(pt_x, rect_lx);
	//		signs &= _mm_movemask_ps(rect_lx_check);
	//		if (signs == 0)
	//			continue;

	//		auto rect_hx_check = _mm_cmple_ps(pt_x, rect_hx);
	//		signs &= _mm_movemask_ps(rect_hx_check);
	//		if (signs == 0)
	//			continue;

	//		break;
	//	}
	//	for (; i < count; ++i)
	//	{
	//		auto& pt = coordinates[points[i]];

	//		if ((pt.y >= rect.ly && pt.y <= rect.hy && pt.x >= rect.lx && pt.x <= rect.hx))
	//			break;
	//	}

	//	this->it = points.begin() + i;
	//}
	void reset(const Rect& r)
	{
		this->rect = r;

		const Rect rect = r;

		auto i = 0;
		auto count = points.size();

		for (; i < count; ++i)
		{
			auto& pt = coordinates[points[i]];

			if ((pt.y >= rect.ly && pt.y <= rect.hy && pt.x >= rect.lx && pt.x <= rect.hx))
				break;
		}

		this->it = points.begin() + i;
	}

	int32_t iterate()
	{
		if (it == points.end())
			return -1;

		auto result = *it;
		do { ++it; } while (it != points.end() && !PointInRect(rect, coordinates[*it]));

		return result;
	}
};

struct CompositeIterator
	: PointIterator
{
	PointIterator* a;
	PointIterator* b;

	int32_t aValue;
	int32_t bValue;

	void reset(PointIterator* a, PointIterator* b)
	{
		this->a = a;
		this->b = b;

		aValue = a->iterate();
		bValue = b->iterate();
	}

	int32_t iterate()
	{
		if (aValue >= 0 && ((bValue < 0) || aValue < bValue))
		{
			auto result = aValue;
			aValue = a->iterate();
			return result;
		}
		if (bValue >= 0)
		{
			auto result = bValue;
			bValue = b->iterate();
			return result;
		}
		return -1;
	}
};

struct Surface
{
	const int depth;
	Rect area;

	Surface(int depth)
		: depth(depth)
	{}

	virtual PointIterator* get_iterator(const Rect& rect) = 0;
};


struct SimpleSurface
	: Surface
{
	Ranks points;

	AllIterator all_points_iterator;
	SimpleIterator simple_iterator;

	SimpleSurface(const Mappings& mappings, Ranks& points, int depth)
		: Surface(depth)
		, all_points_iterator(this->points)
		, simple_iterator(mappings.coordinates, this->points)
	{
		if (points.size() > MinimumSizeToUseMappingSort)
			SortByRank(mappings.points_count, points);
		else
			concurrency::parallel_sort(points.begin(), points.end(), [](int32_t a, int32_t b){ return a < b; });

		area.lx = numeric_limits<float>::max();
		area.hx = -numeric_limits<float>::max();
		area.ly = numeric_limits<float>::max();
		area.hy = -numeric_limits<float>::max();
		for (auto const r : points)
		{
			const auto& pt = mappings.coordinates[r];
			area.lx = min(area.lx, pt.x);
			area.hx = max(area.hx, pt.x);
			area.ly = min(area.ly, pt.y);
			area.hy = max(area.hy, pt.y);
		}

		points.shrink_to_fit();
		this->points.swap(points);
	}

	PointIterator* get_iterator(const Rect& rect)
	{
		if (rect.lx > area.hx || rect.hx < area.lx || rect.ly > area.hy || rect.hy < area.ly)
			return &(null_iterator);

		if (rect.lx <= area.lx && rect.hx >= area.hx && rect.ly <= area.ly && rect.hy >= area.hy)
		{
			all_points_iterator.reset();
			return &(all_points_iterator);
		}

		simple_iterator.reset(rect);
		return &(simple_iterator);
	}
};

struct CompositeSurface
	: Surface
{
	SurfacePtr lower;
	SurfacePtr upper;
	Ranks rank_sorted_points;

	AllIterator all_iterator;
	SimpleIterator simple_iterator;
	CompositeIterator composite_iterator;

	CompositeSurface(const Mappings& mappings, const Ranks& points, int depth)
		: Surface(depth)
		, rank_sorted_points(points)
		, simple_iterator(mappings.coordinates, rank_sorted_points)
		, all_iterator(rank_sorted_points)
	{
		if (rank_sorted_points.size() > MinimumSizeToUseMappingSort)
			SortByRank(mappings.points_count, rank_sorted_points);
		else
			sort(rank_sorted_points.begin(), rank_sorted_points.end(), [](int32_t a, int32_t b){ return a < b; });
	}

	void split(const Mappings& mappings, Ranks& points, int midPoint)
	{
		if (midPoint == 0)
		{
			lower = SurfacePtr(new SimpleSurface(mappings, points, depth + 1));
			upper = SurfacePtr(new SimpleSurface(mappings, Ranks(), depth + 1));
			return;
		}

		auto upper_points = Ranks(points.size() - midPoint);
		copy(points.begin() + midPoint, points.end(), upper_points.begin());

		auto lower_points = Ranks();
		points.resize(midPoint);
		points.shrink_to_fit();
		points.swap(lower_points);

		auto make_lower = [&](){return surface_factory(mappings, lower_points, depth + 1); };
		auto make_upper = [&](){return surface_factory(mappings, upper_points, depth + 1); };

		if (depth < 2)
		{
			auto task_lower = concurrency::create_task(make_lower);
			auto task_upper = concurrency::create_task(make_upper);

			lower = task_lower.get();
			upper = task_upper.get();
		}
		else
		{
			lower = make_lower();
			upper = make_upper();
		}
	}

	virtual PointIterator* get_iterator_directional(const Rect& rect) = 0;

	PointIterator* get_iterator(const Rect& rect)
	{
		if (rect.lx > area.hx || rect.hx < area.lx || rect.ly > area.hy || rect.hy < area.ly)
			return &(null_iterator);

		if (rect.lx <= area.lx && rect.hx >= area.hx && rect.ly <= area.ly && rect.hy >= area.hy)
		{
			all_iterator.reset();
			return &(all_iterator);
		}

		auto common_area = (min(rect.hx, area.hx) - max(rect.lx, area.lx)) * ((min(rect.hy, area.hy) - max(rect.ly, area.ly)));
		auto area_area = (area.hx - area.lx) * (area.hy - area.ly);
		if (common_area / area_area > 0.25)
		{
			simple_iterator.reset(rect);
			return &(simple_iterator);
		}

		auto directional_iterator = get_iterator_directional(rect);
		if (directional_iterator)
			return directional_iterator;

		auto lower_iterator = lower->get_iterator(rect);
		auto upper_iterator = upper->get_iterator(rect);
		if (lower_iterator == &(null_iterator))
			return upper_iterator;
		if (upper_iterator == &(null_iterator))
			return lower_iterator;
		composite_iterator.reset(lower_iterator, upper_iterator);
		return &(composite_iterator);
	}
};

struct CompositeSurfaceX
	: CompositeSurface
{
	CompositeSurfaceX(const Mappings& mappings, Ranks& points, int depth)
		: CompositeSurface(mappings, points, depth)
	{
		if (points.size() > MinimumSizeToUseMappingSort)
			SortByCoordinate(mappings.points_count, points, mappings.rank_idx_to_x_sorted_idxes, mappings.x_sorted_rank_idxes);
		else
			sort(points.begin(), points.end(), [&mappings](int32_t a, const int32_t b){ return mappings.coordinates[a].x < mappings.coordinates[b].x; });

		area.lx = mappings.coordinates[points.front()].x;
		area.hx = mappings.coordinates[points.back()].x;

		area.ly = numeric_limits<float>::max();
		area.hy = -numeric_limits<float>::max();
		for (auto const r : points)
		{
			const auto& pt = mappings.coordinates[r];
			area.ly = min(area.ly, pt.y);
			area.hy = max(area.hy, pt.y);
		}

		auto midPoint = (int)points.size() / 2;
		while (midPoint > 0 && mappings.coordinates[points[midPoint]].x == mappings.coordinates[points[midPoint + 1]].x)
			midPoint--;

		split(mappings, points, midPoint);
	}

	PointIterator* get_iterator_directional(const Rect& rect)
	{
		if (rect.lx > lower->area.hx)
			return upper->get_iterator(rect);

		if (rect.hx < upper->area.lx)
			return lower->get_iterator(rect);

		return nullptr;
	}
};

struct CompositeSurfaceY
	: CompositeSurface
{
	CompositeSurfaceY(const Mappings& mappings, Ranks& points, int depth)
		: CompositeSurface(mappings, points, depth)
	{
		if (points.size() > MinimumSizeToUseMappingSort)
			SortByCoordinate(mappings.points_count, points, mappings.rank_idx_to_y_sorted_idxes, mappings.y_sorted_rank_idxes);
		else
			sort(points.begin(), points.end(), [&mappings](int32_t a, const int32_t b){ return mappings.coordinates[a].y < mappings.coordinates[b].y; });

		area.ly = mappings.coordinates[points.front()].y;
		area.hy = mappings.coordinates[points.back()].y;

		area.lx = numeric_limits<float>::max();
		area.hx = -numeric_limits<float>::max();
		for (auto const r : points)
		{
			auto pt = mappings.coordinates[r];
			area.lx = min(area.lx, pt.x);
			area.hx = max(area.hx, pt.x);
		}

		auto midPoint = (int)points.size() / 2;
		while (midPoint > 0 && mappings.coordinates[points[midPoint]].y == mappings.coordinates[points[midPoint + 1]].y)
			midPoint--;

		split(mappings, points, midPoint);
	}

	PointIterator* get_iterator_directional(const Rect& rect)
	{
		if (rect.ly > lower->area.hy)
			return upper->get_iterator(rect);

		if (rect.hy < upper->area.ly)
			return lower->get_iterator(rect);

		return nullptr;
	}
};


SurfacePtr surface_factory(const Mappings& mappings, Ranks& points, int depth)
{
	if (points.size() < 50)
		return SurfacePtr(new SimpleSurface(mappings, points, depth));

	if (depth % 2 == 0)
		return SurfacePtr(new CompositeSurfaceX(mappings, points, depth));

	return SurfacePtr(new CompositeSurfaceY(mappings, points, depth));
}

struct SearchContext
{
	SurfacePtr top;
	Coordinates coordinates;
	Ids ids;

	SearchContext(const Point* points_begin, const Point* points_end)
	{
		auto start_time = chrono::system_clock::now();

		auto objects = points_end - points_begin;
		if (objects > std::numeric_limits<int32_t>::max())
			return;

		auto points_count = (int32_t)objects;
		coordinates.resize(points_count);
		ids.resize(points_count);

		auto ranks = Ranks(points_count, -1);
		auto points = vector<Point>(points_count);
		for (auto it = points_begin; it != points_end; ++it)
		{
			auto idx = it->rank;
			if (idx < 0 || idx >= points_count || ranks[idx] != -1)
				return;
			coordinates[idx] = Coordinate(it->x, it->y);
			ids[idx] = it->id;
			ranks[idx] = idx;
			points[idx] = *it;
		}
		Mappings mappings(points_count, coordinates, ids);

		concurrency::parallel_sort(points.begin(), points.end(), [](const Point& a, const Point& b) { return a.x < b.x; });
		for (auto i = 0; i < points_count; ++i)
		{
			mappings.x_sorted_rank_idxes[i] = points[i].rank;
			mappings.rank_idx_to_x_sorted_idxes[points[i].rank] = i;
		}

		concurrency::parallel_sort(points.begin(), points.end(), [](const Point& a, const Point& b) { return a.y < b.y; });
		for (auto i = 0; i < points_count; ++i)
		{
			mappings.y_sorted_rank_idxes[i] = points[i].rank;
			mappings.rank_idx_to_y_sorted_idxes[points[i].rank] = i;
		}

		top = surface_factory(mappings, ranks, 0);
	}

	void create_pt(int32_t r, Point* pt) const
	{
		pt->id = ids[r];
		pt->rank = r;
		pt->x = coordinates[r].x;
		pt->y = coordinates[r].y;
	}

	int32_t search(const Rect& rect, const int32_t count, Point* out_points) const
	{
		auto found_count = 0;
		auto iterator = top->get_iterator(rect);

		for (auto p = iterator->iterate(); p != -1; p = iterator->iterate())
		{
			create_pt(p, out_points++);
			if (++found_count == count)
				break;
		}
		return found_count;
	}
};

extern "C" __declspec(dllexport) SearchContext* __stdcall create(const Point* points_begin, const Point* points_end)
{
	return new SearchContext(points_begin, points_end);
}

extern "C" __declspec(dllexport) int32_t __stdcall search(SearchContext* sc, const Rect rect, const int32_t count, Point* out_points)
{
	return sc->search(rect, count, out_points);
}

extern "C" __declspec(dllexport) SearchContext* __stdcall destroy(SearchContext* sc)
{
	delete sc;
	return nullptr;
}
```

sse2
```
class GetNextIdxSplit
{
	static int get_next_idx_lxhxlyhy(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly && y <= r.hy)
			{
				auto x = splitCoordinates.xs[i];
				if (x >= r.lx && x <= r.hx)
					return i;
			}
		}

		auto ys_ptr = &splitCoordinates.ys[0];
		auto xs_ptr = &splitCoordinates.xs[0];
		auto rly = _mm_set1_ps(r.ly);
		auto rhy = _mm_set1_ps(r.hy);
		auto rlx = _mm_set1_ps(r.lx);
		auto rhx = _mm_set1_ps(r.hx);
		for (; i < count - 4; i += 4)
		{
			auto ys = _mm_load_ps(ys_ptr + i);
			auto rly_check = _mm_cmpge_ps(ys, rly);
			auto rhy_check = _mm_cmple_ps(ys, rhy);
			auto mm_ys = _mm_movemask_ps(rly_check) & _mm_movemask_ps(rhy_check);
			if (!mm_ys)
				continue;

			auto xs = _mm_load_ps(xs_ptr + i);
			auto rlx_check = _mm_cmpge_ps(xs, rlx);
			auto rhx_check = _mm_cmple_ps(xs, rhx);
			auto mm_xs = _mm_movemask_ps(rlx_check) & _mm_movemask_ps(rhx_check);
			if (mm_ys & mm_xs)
				break;
		}

		for (; i < count; ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly && y <= r.hy)
			{
				auto x = splitCoordinates.xs[i];
				if (x >= r.lx && x <= r.hx)
					return i;
			}
		}

		return count;
	}

	// done
	static int get_next_idx_lxhxly(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto x = splitCoordinates.xs[i];
			if (x >= r.lx && x <= r.hx)
			{
				auto y = splitCoordinates.ys[i];
				if (y >= r.ly)
				{
					return i;
				}
			}
		}

		auto ys_ptr = &splitCoordinates.ys[0];
		auto xs_ptr = &splitCoordinates.xs[0];
		auto rly = _mm_set1_ps(r.ly);
		auto rlx = _mm_set1_ps(r.lx);
		auto rhx = _mm_set1_ps(r.hx);
		for (; i < count - 4; i += 4)
		{
			auto xs = _mm_load_ps(xs_ptr + i);
			auto rlx_check = _mm_cmpge_ps(xs, rlx);
			auto rhx_check = _mm_cmple_ps(xs, rhx);
			auto mm_xs = _mm_movemask_ps(rlx_check) & _mm_movemask_ps(rhx_check);
			if (!mm_xs)
				continue;

			auto ys = _mm_load_ps(ys_ptr + i);
			auto rly_check = _mm_cmpge_ps(ys, rly);
			auto mm_ys = _mm_movemask_ps(rly_check);
			if (mm_ys & mm_xs)
				break;

		}

		for (; i < count; ++i)
		{
			auto x = splitCoordinates.xs[i];
			if (x >= r.lx && x <= r.hx)
			{
				auto y = splitCoordinates.ys[i];
				if (y >= r.ly)
				{
					return i;
				}
			}
		}

		return count;
	}

	// done
	static int get_next_idx_lxhxhy(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto x = splitCoordinates.xs[i];
			if (x >= r.lx && x <= r.hx)
			{
				auto y = splitCoordinates.ys[i];
				if (y <= r.hy)
					return i;
			}
		}

		auto ys_ptr = &splitCoordinates.ys[0];
		auto xs_ptr = &splitCoordinates.xs[0];
		auto rhy = _mm_set1_ps(r.hy);
		auto rlx = _mm_set1_ps(r.lx);
		auto rhx = _mm_set1_ps(r.hx);
		for (; i < count - 4; i += 4)
		{
			auto xs = _mm_load_ps(xs_ptr + i);
			auto rlx_check = _mm_cmpge_ps(xs, rlx);
			auto rhx_check = _mm_cmple_ps(xs, rhx);
			auto mm_xs = _mm_movemask_ps(rlx_check) & _mm_movemask_ps(rhx_check);
			if (!mm_xs)
				continue;

			auto ys = _mm_load_ps(ys_ptr + i);
			auto rhy_check = _mm_cmple_ps(ys, rhy);
			auto mm_ys = _mm_movemask_ps(rhy_check);
			if (mm_ys & mm_xs)
				break;
		}

		for (; i < count; ++i)
		{
			auto x = splitCoordinates.xs[i];
			if (x >= r.lx && x <= r.hx)
			{
				auto y = splitCoordinates.ys[i];
				if (y <= r.hy)
					return i;
			}
		}

		return count;
	}

	static int get_next_idx_lxhx(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto x = splitCoordinates.xs[i];
			if (x >= r.lx && x <= r.hx)
				return i;
		}

		auto ptr = &splitCoordinates.xs[0];
		auto rlx = _mm_set1_ps(r.lx);
		auto rhx = _mm_set1_ps(r.hx);
		for (; i < count - 4; i += 4)
		{
			auto xs = _mm_load_ps(ptr + i);
			auto rlx_check = _mm_cmpge_ps(xs, rlx);
			auto rhx_check = _mm_cmple_ps(xs, rhx);
			if (_mm_movemask_ps(rlx_check) & _mm_movemask_ps(rhx_check))
				break;
		}

		for (; i < count; ++i)
		{
			auto x = splitCoordinates.xs[i];
			if (x >= r.lx && x <= r.hx)
			{
				return i;
			}
		}

		return count;
	}

	// done
	static int get_next_idx_lxlyhy(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly && y <= r.hy)
			{
				auto x = splitCoordinates.xs[i];
				if (x >= r.lx)
					return i;
			}
		}

		auto ys_ptr = &splitCoordinates.ys[0];
		auto xs_ptr = &splitCoordinates.xs[0];
		auto rly = _mm_set1_ps(r.ly);
		auto rhy = _mm_set1_ps(r.hy);
		auto rlx = _mm_set1_ps(r.lx);
		for (; i < count - 4; i += 4)
		{
			auto ys = _mm_load_ps(ys_ptr + i);
			auto rly_check = _mm_cmpge_ps(ys, rly);
			auto rhy_check = _mm_cmple_ps(ys, rhy);
			auto mm_ys = _mm_movemask_ps(rly_check) & _mm_movemask_ps(rhy_check);
			if (!mm_ys)
				continue;

			auto xs = _mm_load_ps(xs_ptr + i);
			auto rlx_check = _mm_cmpge_ps(xs, rlx);
			auto mm_xs = _mm_movemask_ps(rlx_check);
			if (mm_ys & mm_xs)
				break;
		}

		for (; i < count; ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly && y <= r.hy)
			{
				auto x = splitCoordinates.xs[i];
				if (x >= r.lx)
					return i;
			}
		}

		return count;
	}

	static int get_next_idx_lxly(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly)
			{
				auto x = splitCoordinates.xs[i];
				if (x >= r.lx)
					return i;
			}
		}

		auto ys_ptr = &splitCoordinates.ys[0];
		auto xs_ptr = &splitCoordinates.xs[0];
		auto rly = _mm_set1_ps(r.ly);
		auto rlx = _mm_set1_ps(r.lx);
		for (; i < count - 4; i += 4)
		{
			auto ys = _mm_load_ps(ys_ptr + i);
			auto rly_check = _mm_cmpge_ps(ys, rly);
			auto mm_ys = _mm_movemask_ps(rly_check);
			if (!mm_ys)
				continue;

			auto xs = _mm_load_ps(xs_ptr + i);
			auto rlx_check = _mm_cmpge_ps(xs, rlx);
			auto mm_xs = _mm_movemask_ps(rlx_check);
			if (mm_ys & mm_xs)
				break;
		}

		for (; i < count; ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly)
			{
				auto x = splitCoordinates.xs[i];
				if (x >= r.lx)
					return i;
			}
		}

		return count;
	}

	static int get_next_idx_lxhy(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y <= r.hy)
			{
				auto x = splitCoordinates.xs[i];
				if (x >= r.lx)
					return i;
			}
		}

		auto ys_ptr = &splitCoordinates.ys[0];
		auto xs_ptr = &splitCoordinates.xs[0];
		auto rhy = _mm_set1_ps(r.hy);
		auto rlx = _mm_set1_ps(r.lx);
		for (; i < count - 4; i += 4)
		{
			auto ys = _mm_load_ps(ys_ptr + i);
			auto rhy_check = _mm_cmple_ps(ys, rhy);
			auto mm_ys = _mm_movemask_ps(rhy_check);
			if (!mm_ys)
				continue;

			auto xs = _mm_load_ps(xs_ptr + i);
			auto rlx_check = _mm_cmpge_ps(xs, rlx);
			auto mm_xs = _mm_movemask_ps(rlx_check);
			if (mm_ys & mm_xs)
				break;
		}

		for (; i < count; ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y <= r.hy)
			{
				auto x = splitCoordinates.xs[i];
				if (x >= r.lx)
					return i;
			}
		}

		return count;
	}

	static int get_next_idx_lx(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto x = splitCoordinates.xs[i];
			if (x >= r.lx)
				return i;
		}

		auto xs_ptr = &splitCoordinates.xs[0];
		auto rlx = _mm_set1_ps(r.lx);
		for (; i < count - 4; i += 4)
		{
			auto xs = _mm_load_ps(xs_ptr + i);
			auto rlx_check = _mm_cmpge_ps(xs, rlx);
			auto mm_xs = _mm_movemask_ps(rlx_check);
			if (mm_xs)
				break;
		}

		for (; i < count; ++i)
		{
			auto x = splitCoordinates.xs[i];
			if (x >= r.lx)
				return i;
		}

		return count;
	}

	static int get_next_idx_hxlyhy(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly && y <= r.hy)
			{
				auto x = splitCoordinates.xs[i];
				if (x <= r.hx)
					return i;
			}
		}

		auto ys_ptr = &splitCoordinates.ys[0];
		auto xs_ptr = &splitCoordinates.xs[0];
		auto rly = _mm_set1_ps(r.ly);
		auto rhy = _mm_set1_ps(r.hy);
		auto rhx = _mm_set1_ps(r.hx);
		for (; i < count - 4; i += 4)
		{
			auto ys = _mm_load_ps(ys_ptr + i);
			auto rly_check = _mm_cmpge_ps(ys, rly);
			auto rhy_check = _mm_cmple_ps(ys, rhy);
			auto mm_ys = _mm_movemask_ps(rly_check) & _mm_movemask_ps(rhy_check);
			if (!mm_ys)
				continue;

			auto xs = _mm_load_ps(xs_ptr + i);
			auto rhx_check = _mm_cmple_ps(xs, rhx);
			auto mm_xs = _mm_movemask_ps(rhx_check);
			if (mm_ys & mm_xs)
				break;
		}

		for (; i < count; ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly && y <= r.hy)
			{
				auto x = splitCoordinates.xs[i];
				if (x <= r.hx)
					return i;
			}
		}

		return count;
	}

	static int get_next_idx_hxly(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly)
			{
				auto x = splitCoordinates.xs[i];
				if (x <= r.hx)
					return i;
			}
		}

		auto ys_ptr = &splitCoordinates.ys[0];
		auto xs_ptr = &splitCoordinates.xs[0];
		auto rly = _mm_set1_ps(r.ly);
		auto rhx = _mm_set1_ps(r.hx);
		for (; i < count - 4; i += 4)
		{
			auto ys = _mm_load_ps(ys_ptr + i);
			auto rly_check = _mm_cmpge_ps(ys, rly);
			auto mm_ys = _mm_movemask_ps(rly_check);
			if (!mm_ys)
				continue;

			auto xs = _mm_load_ps(xs_ptr + i);
			auto rhx_check = _mm_cmple_ps(xs, rhx);
			auto mm_xs = _mm_movemask_ps(rhx_check);
			if (mm_ys & mm_xs)
				break;
		}

		for (; i < count; ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly)
			{
				auto x = splitCoordinates.xs[i];
				if (x <= r.hx)
					return i;
			}
		}

		return count;
	}

	static int get_next_idx_hxhy(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y <= r.hy)
			{
				auto x = splitCoordinates.xs[i];
				if (x <= r.hx)
					return i;
			}
		}

		auto ys_ptr = &splitCoordinates.ys[0];
		auto xs_ptr = &splitCoordinates.xs[0];
		auto rhy = _mm_set1_ps(r.hy);
		auto rhx = _mm_set1_ps(r.hx);
		for (; i < count - 4; i += 4)
		{
			auto ys = _mm_load_ps(ys_ptr + i);
			auto rhy_check = _mm_cmple_ps(ys, rhy);
			auto mm_ys = _mm_movemask_ps(rhy_check);
			if (!mm_ys)
				continue;

			auto xs = _mm_load_ps(xs_ptr + i);
			auto rhx_check = _mm_cmple_ps(xs, rhx);
			auto mm_xs = _mm_movemask_ps(rhx_check);
			if (mm_ys & mm_xs)
				break;
		}

		for (; i < count; ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y <= r.hy)
			{
				auto x = splitCoordinates.xs[i];
				if (x <= r.hx)
					return i;
			}
		}

		return count;
	}

	static int get_next_idx_hx(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto x = splitCoordinates.xs[i];
			if (x <= r.hx)
				return i;
		}

		auto xs_ptr = &splitCoordinates.xs[0];
		auto rhx = _mm_set1_ps(r.hx);
		for (; i < count - 4; i += 4)
		{
			auto xs = _mm_load_ps(xs_ptr + i);
			auto rhx_check = _mm_cmple_ps(xs, rhx);
			auto mm_xs = _mm_movemask_ps(rhx_check);
			if (mm_xs)
				break;
		}

		for (; i < count; ++i)
		{
			auto x = splitCoordinates.xs[i];
			if (x <= r.hx)
				return i;
		}

		return count;
	}

	static int get_next_idx_lyhy(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly && y <= r.hy)
				return i;
		}

		auto ptr = &splitCoordinates.ys[0];
		auto rly = _mm_set1_ps(r.ly);
		auto rhy = _mm_set1_ps(r.hy);
		for (; i < count-4; i+=4)
		{
			auto ys = _mm_load_ps(ptr + i);
			auto rly_check = _mm_cmpge_ps(ys, rly);
			auto rhy_check = _mm_cmple_ps(ys, rhy);
			if (_mm_movemask_ps(rly_check) & _mm_movemask_ps(rhy_check))
				break;
		}

		for (; i < count; ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly && y <= r.hy)
			{
				return i;
			}
		}

		return count;
	}

	static int get_next_idx_ly(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly)
				return i;
		}

		auto ptr = &splitCoordinates.ys[0];
		auto rly = _mm_set1_ps(r.ly);
		for (; i < count - 4; i += 4)
		{
			auto ys = _mm_load_ps(ptr + i);
			auto rly_check = _mm_cmpge_ps(ys, rly);
			if (_mm_movemask_ps(rly_check))
				break;
		}

		for (; i < count; ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y >= r.ly)
			{
				return i;
			}
		}

		return count;
	}

	static int get_next_idx_hy(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		auto count = (int)points.size();

		Rect r = rect;
		auto i = idx;

		for (; i < count && (i & 3); ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y <= r.hy)
				return i;
		}

		auto ptr = &splitCoordinates.ys[0];
		auto rhy = _mm_set1_ps(r.hy);
		for (; i < count - 4; i += 4)
		{
			auto ys = _mm_load_ps(ptr + i);
			auto rhy_check = _mm_cmple_ps(ys, rhy);
			if (_mm_movemask_ps(rhy_check))
				break;
		}

		for (; i < count; ++i)
		{
			auto y = splitCoordinates.ys[i];
			if (y <= r.hy)
			{
				return i;
			}
		}

		return count;
	}

	static int get_next_idx_(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx)
	{
		return idx;
	}

public:
	typedef int(*FunctionDefinition)(const Ranks& points, const SplitCoordinates& splitCoordinates, Rect rect, int idx);

	static FunctionDefinition get_next_idx(bool check_lx, bool check_hx, bool check_ly, bool check_hy)
	{
		if (check_lx)
		{
			if (check_hx)
			{
				if (check_ly)
				{
					if (check_hy)
						return get_next_idx_lxhxlyhy;
					else
						return get_next_idx_lxhxly;
				}
				else
				{
					if (check_hy)
						return get_next_idx_lxhxhy;
					else
						return get_next_idx_lxhx;
				}
			}
			else
			{
				if (check_ly)
				{
					if (check_hy)
						return get_next_idx_lxlyhy;
					else
						return get_next_idx_lxly;
				}
				else
				{
					if (check_hy)
						return get_next_idx_lxhy;
					else
						return get_next_idx_lx;
				}
			}
		}
		else
		{
			if (check_hx)
			{
				if (check_ly)
				{
					if (check_hy)
						return get_next_idx_hxlyhy;
					else
						return get_next_idx_hxly;
				}
				else
				{
					if (check_hy)
						return get_next_idx_hxhy;
					else
						return get_next_idx_hx;
				}
			}
			else
			{
				if (check_ly)
				{
					if (check_hy)
						return get_next_idx_lyhy;
					else
						return get_next_idx_ly;
				}
				else
				{
					if (check_hy)
						return get_next_idx_hy;
					else
						return get_next_idx_;
				}
			}
		}
	}

};

```